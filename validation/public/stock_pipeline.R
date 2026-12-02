# The public campaign as someone does it in R: for every GWAS locus and every tissue, read the
# locus from the two tabix-indexed tables, and run coloc.abf() for every gene that has eQTL
# statistics there. One R session for a list of loci.
#   Rscript stock_pipeline.R LOCI.tsv DATASETS.tsv OUT.tsv [first] [last] [digest]
# LOCI.tsv: region_id chr start end sumstats (a GWAS Catalog harmonised table, bgzip and tabix)
# DATASETS.tsv: tissue path n_min (eQTL Catalogue "all" table of a tissue, bgzip and tabix)
# OUT.tsv: one row per pair (locus, tissue, gene): the six numbers of the summary with all
# their bits and in decimal, and, with "digest", the MD5 of everything coloc.abf returned.
# The rules of the pipeline (which variants, which N) are in docs/VALIDATION.md.
suppressMessages({library(coloc); library(data.table)})
a <- commandArgs(TRUE)
loci <- fread(a[1], sep = "\t"); sets <- fread(a[2], sep = "\t", header = TRUE)
out <- a[3]; first <- if (length(a) > 3) as.integer(a[4]) else 1L; last <- if (length(a) > 4) as.integer(a[5]) else nrow(loci)
digest <- length(a) > 5 && a[6] == "digest"
MIN_COMMON <- 50L
tab <- function(path, chr, start, end, header) {
  d <- fread(cmd = sprintf("tabix %s %s:%d-%d", shQuote(path), chr, start, end), sep = "\t", header = FALSE, na.strings = c("NA", ""), showProgress = FALSE)
  if (nrow(d)) setnames(d, header[seq_len(ncol(d))])
  d
}
header_of <- function(path) strsplit(system(sprintf("gzip -cd %s 2>/dev/null | head -1", shQuote(path)), intern = TRUE), "\t", fixed = TRUE)[[1]]
hex <- function(x) sprintf("%a", x)
dump <- function(tag, x) {
  if (is.data.frame(x) || is.list(x)) return(unlist(lapply(names(x), function(n) dump(paste0(tag, "$", n), x[[n]]))))
  paste(tag, paste(if (is.double(x)) ifelse(is.na(x) & !is.nan(x), "NA", hex(x)) else as.character(x), collapse = " "))
}
md5 <- function(lines) { f <- tempfile(tmpdir = "/dev/shm"); writeLines(lines, f); on.exit(unlink(f)); unname(tools::md5sum(f)) }
heads <- list(); rows <- list(); t_all <- proc.time()
for (i in first:last) { L <- loci[i]
  if (is.null(heads[[L$sumstats]])) heads[[L$sumstats]] <- header_of(L$sumstats)
  t0 <- proc.time()
  g <- tab(L$sumstats, L$chr, L$start, L$end, heads[[L$sumstats]])
  if (!nrow(g)) next                                    # no GWAS statistics in the window
  g <- g[!is.na(beta) & !is.na(standard_error) & standard_error > 0 & !is.na(effect_allele_frequency) & effect_allele_frequency > 0 & effect_allele_frequency < 1]
  cc <- "cases" %in% names(g)
  k1 <- paste(g$chromosome, g$base_pair_location, g$other_allele, g$effect_allele, sep = ":")
  k2 <- paste(g$chromosome, g$base_pair_location, g$effect_allele, g$other_allele, sep = ":")
  t_read_g <- (proc.time() - t0)[1:3]
  for (s in seq_len(nrow(sets))) {
    if (is.null(heads[[sets$path[s]]])) heads[[sets$path[s]]] <- header_of(sets$path[s])
    t0 <- proc.time()
    e <- tab(sets$path[s], L$chr, L$start, L$end, heads[[sets$path[s]]])
    if (!nrow(e)) next                                  # no gene has statistics in the window
    e <- e[!is.na(beta) & !is.na(se) & se > 0 & !is.na(maf) & maf > 0 & maf < 1]
    e[, key := paste(chromosome, position, ref, alt, sep = ":")]
    keys <- unique(e$key)
    snp <- ifelse(k1 %in% keys, k1, ifelse(k2 %in% keys, k2, k1))
    gg <- g[!duplicated(snp)]; gsnp <- snp[!duplicated(snp)]
    d1 <- list(snp = gsnp, position = gg$base_pair_location, beta = gg$beta, varbeta = gg$standard_error^2,
               MAF = pmin(gg$effect_allele_frequency, 1 - gg$effect_allele_frequency), N = max(gg$n), type = if (cc) "cc" else "quant")
    t_read_e <- (proc.time() - t0)[1:3]
    genes <- unique(e$molecular_trait_id)
    for (gene in genes) {
      t0 <- proc.time()
      x <- e[molecular_trait_id == gene]; x <- x[!duplicated(key)]
      n_common <- sum(x$key %in% gsnp)
      if (n_common < MIN_COMMON) next
      d2 <- list(snp = x$key, position = x$position, beta = x$beta, varbeta = x$se^2, MAF = x$maf, N = max(x$an) / 2, type = "quant")
      warns <- character(0)
      r <- withCallingHandlers(tryCatch({ capture.output(v <- coloc.abf(d1, d2)); v }, error = function(err) conditionMessage(err)),
                               warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
      tc <- (proc.time() - t0)[1:3]
      if (is.character(r)) { rows[[length(rows) + 1]] <- data.table(region_id = L$region_id, tissue = sets$tissue[s], gene = gene, status = "error", message = r); next }
      sm <- r$summary
      rows[[length(rows) + 1]] <- data.table(region_id = L$region_id, tissue = sets$tissue[s], gene = gene, status = "ok", n1 = length(gsnp), n2 = nrow(x), nsnps = sm[[1]],
        H0 = hex(sm[[2]]), H1 = hex(sm[[3]]), H2 = hex(sm[[4]]), H3 = hex(sm[[5]]), H4 = hex(sm[[6]]), PP.H4 = signif(sm[[6]], 6),
        priors = paste(hex(r$priors), collapse = " "), n_warnings = length(warns), warnings_md5 = if (digest && length(warns)) md5(warns) else "-",
        results_md5 = if (digest) md5(dump("r", r$results)) else "-", cpu_s = tc[[1]] + tc[[2]], message = "")
    }
    rows[[length(rows) + 1]] <- data.table(region_id = L$region_id, tissue = sets$tissue[s], gene = ".read", status = "read", n1 = nrow(g), n2 = nrow(e),
      cpu_s = t_read_e[[1]] + t_read_e[[2]] + if (s == 1) t_read_g[[1]] + t_read_g[[2]] else 0, message = "")
  }
  if (i %% 20 == 0 || i == last) { fwrite(rbindlist(rows, fill = TRUE), out, sep = "\t", quote = FALSE, na = "NA"); cat(sprintf("%d of %d loci, %d rows, %.0f s\n", i - first + 1, last - first + 1, length(rows), (proc.time() - t_all)[[3]])) }
}
fwrite(rbindlist(rows, fill = TRUE), out, sep = "\t", quote = FALSE, na = "NA")
cat("PIPELINE_DONE\n")
