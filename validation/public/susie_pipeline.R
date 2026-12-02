# coloc.susie() on the pairs written by susie_prep.py, as someone does it in R: one session,
# for each pair read the two tables and the LD matrix, call coloc.susie.
#   Rscript susie_pipeline.R INDIR OUTDIR [first] [last]
# Written per pair: OUTDIR/<k>.summary.tsv and <k>.results.tsv with every number in C99
# hexadecimal, <k>.warnings.txt; and OUTDIR/times.tsv (seconds per pair).
suppressMessages({library(coloc); library(data.table)})
a <- commandArgs(TRUE)
pairs <- fread(file.path(a[1], "pairs.tsv"), sep = "\t"); out <- a[2]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
first <- if (length(a) > 2) as.integer(a[3]) else 1L; last <- if (length(a) > 3) as.integer(a[4]) else nrow(pairs)
hexdf <- function(d) { d <- as.data.frame(d); for (n in names(d)) if (is.double(d[[n]])) d[[n]] <- ifelse(is.na(d[[n]]), "NA", sprintf("%a", d[[n]])); d }
times <- list()
for (i in first:last) { P <- pairs[i]; dir <- file.path(a[1], P$k)
  t0 <- proc.time()
  t1 <- fread(file.path(dir, "d1.tsv"), sep = "\t"); t2 <- fread(file.path(dir, "d2.tsv"), sep = "\t")
  ld <- as.matrix(fread(file.path(dir, "ld.tsv"), sep = "\t", header = TRUE)); rownames(ld) <- colnames(ld)
  d1 <- list(snp = t1$snp, position = t1$position, beta = t1$beta, varbeta = t1$varbeta, MAF = t1$MAF, N = P$N1, type = P$type1, LD = ld)
  d2 <- list(snp = t2$snp, position = t2$position, beta = t2$beta, varbeta = t2$varbeta, MAF = t2$MAF, N = P$N2, type = "quant", LD = ld)
  warns <- character(0)
  set.seed(1)
  r <- withCallingHandlers(tryCatch({ capture.output(v <- coloc.susie(d1, d2)); v }, error = function(e) conditionMessage(e)),
                           warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  pre <- file.path(out, P$k)
  if (is.character(r)) writeLines(paste("Error:", r), paste0(pre, ".summary.tsv"))
  else if (is.null(r$summary)) writeLines("nsnps\nNA", paste0(pre, ".summary.tsv"))
  else { fwrite(hexdf(r$summary), paste0(pre, ".summary.tsv"), sep = "\t", quote = FALSE); fwrite(hexdf(r$results), paste0(pre, ".results.tsv"), sep = "\t", quote = FALSE) }
  writeLines(warns, paste0(pre, ".warnings.txt"))
  times[[length(times) + 1]] <- data.frame(k = P$k, variants = P$variants, sets = if (is.list(r) && !is.null(r$summary)) nrow(r$summary) else 0L, seconds = (proc.time() - t0)[[3]])
}
fwrite(rbindlist(times), file.path(out, sprintf("times_%d_%d.tsv", first, last)), sep = "\t")
