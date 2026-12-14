# coloc_fast from R: the functions of coloc, computed by the coloc_fast program.
#
#   source("coloc_fast.R")
#   res <- coloc_fast_abf(dataset1, dataset2)             # as coloc::coloc.abf(dataset1, dataset2)
#   res$summary; res$results; res$priors
#
# The datasets are the lists coloc takes (snp, beta, varbeta or pvalues and MAF, N, type, s, sdY,
# position). The program is found on the PATH, or name it: options(coloc_fast.bin = "/path/coloc_fast").
# With exact = TRUE the result is that of coloc 5.2.3 to the last bit, rows in the order of merge();
# by default the rows stay in the order of dataset1.
# The lists are checked as coloc checks them before they are written (lengths, snp as text, numbers); coloc_fast_susie()
# and coloc_fast_bf_bf() return the data.tables that coloc returns. Numbers go to the program as text that
# reads back to the same double (17 significant digits), so nothing is lost on the way.
#
# For one pair, most of the time is the start of the program and the two files; coloc itself is
# as fast for a single call. The gain is in `coloc_fast batch`, which reads the tables itself.

.coloc_fast_bin <- function() getOption("coloc_fast.bin", Sys.which("coloc_fast")[[1]])
.coloc_fast_num <- function(x) if (is.double(x)) { s <- sprintf("%.17g", x); s[is.na(x)] <- "NA"; s } else as.character(x)
# The checks of check_dataset() that are lost on the way through a table (a short column is
# recycled, a factor becomes text, a number kept as text is read back as a number): done here,
# on the list, with the messages of coloc. The others are made by the program.
.coloc_fast_check <- function(d, suffix) {
  if (!is.list(d)) stop("dataset ", suffix, ": is not a list", call. = FALSE)
  nd <- intersect(names(d), c("beta", "varbeta", "pvalues", "MAF", "snp", "position", "N", "type", "s", "sdY"))
  if ("snp" %in% nd && is.factor(d$snp)) stop("dataset ", suffix, ": snp should be a character vector but is a factor", call. = FALSE)
  if ("MAF" %in% nd && !is.numeric(d$MAF)) stop("dataset ", suffix, ": MAF should be a numeric, strictly >0 & <1", call. = FALSE)
  for (v in intersect(nd, c("beta", "varbeta", "pvalues"))) if (!is.numeric(d[[v]]) && !all(is.na(d[[v]])))
    stop("non-numeric argument to binary operator", call. = FALSE)
  l <- -1
  for (v in intersect(nd, c("pvalues", "MAF", "beta", "varbeta", "snp", "position")))
    if (l < 0) l <- length(d[[v]]) else if (length(d[[v]]) != l) stop("dataset ", suffix, ": lengths of inputs don't match: ", call. = FALSE)
  if ("s" %in% nd && length(d$s) > 1) stop("'length = ", length(d$s), "' in coercion to 'logical(1)'", call. = FALSE)
  if ("sdY" %in% nd && length(d$sdY) > 1)
    stop("dataset ", suffix, ": sdY must be one number; coloc recycles a vector over the variants, which coloc_fast does not do", call. = FALSE)
  invisible(NULL)
}
.coloc_fast_write <- function(d, path, suffix = "") {
  .coloc_fast_check(d, suffix)
  vec <- intersect(names(d), c("snp", "position", "beta", "varbeta", "pvalues", "MAF"))
  n <- length(d[[vec[1]]])
  # a vector N is recycled over the variants, as in coloc
  if ("N" %in% names(d) && length(d$N) > 1 && length(d$N) != n) {
    if (n %% length(d$N) != 0) warning("longer object length is not a multiple of shorter object length", call. = FALSE)
    d$N <- rep_len(d$N, n)
  }
  if ("N" %in% names(d) && length(d$N) == n && n > 1) vec <- c(vec, "N")
  tab <- as.data.frame(lapply(d[vec], .coloc_fast_num), stringsAsFactors = FALSE)
  utils::write.table(tab, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  vec
}
.coloc_fast_args <- function(d, k, in_table) {
  a <- character(0)
  if (!is.null(d$type)) a <- c(a, paste0("--type", k), d$type)
  for (e in c(N = "--n", s = "--s", sdY = "--sdy")) { nm <- names(which(c(N = "--n", s = "--s", sdY = "--sdy") == e))
    if (!is.null(d[[nm]]) && !(nm %in% in_table)) a <- c(a, paste0(e, k), sprintf("%.17g", d[[nm]][1])) }
  a
}
.coloc_fast_run <- function(args) {
  bin <- .coloc_fast_bin()
  if (!nzchar(bin)) stop("the coloc_fast program was not found: put it on the PATH or set options(coloc_fast.bin = )")
  err <- tempfile()
  status <- suppressWarnings(system2(bin, shQuote(args), stdout = FALSE, stderr = err))
  msg <- readLines(err, warn = FALSE); unlink(err)
  for (w in sub("^Warning: ", "", grep("^Warning: ", msg, value = TRUE))) warning(w, call. = FALSE)
  if (status != 0) { e <- grep("^Error: ", msg); stop(paste(sub("^Error: ", "", msg[if (length(e)) e[1]:length(msg) else seq_along(msg)]), collapse = "\n"), call. = FALSE) }
  invisible(NULL)
}
# What coloc.susie() and coloc.bf_bf() return: data.tables, and for "no credible set" only data.table(nsnps = NA).
# Without the data.table package (coloc needs it, so it is there wherever coloc is) data frames are returned.
.coloc_fast_table <- function(x) if (requireNamespace("data.table", quietly = TRUE)) data.table::as.data.table(x) else x
.coloc_fast_signals <- function(out, p1, p2, p12) {
  s <- .coloc_fast_read(paste0(out, ".summary.tsv"))
  if (identical(names(s), "nsnps")) return(.coloc_fast_table(data.frame(nsnps = NA)))
  res <- list(summary = .coloc_fast_table(s))
  if (file.exists(paste0(out, ".results.tsv"))) { res$results <- .coloc_fast_table(.coloc_fast_read(paste0(out, ".results.tsv"))); res$priors <- c(p1 = p1, p2 = p2, p12 = p12) }
  res
}
.coloc_fast_read <- function(path) utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, colClasses = NA, na.strings = "NA")

coloc_fast_abf <- function(dataset1, dataset2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5, exact = FALSE) {
  dir <- tempfile("coloc_fast_"); dir.create(dir); on.exit(unlink(dir, recursive = TRUE))
  f1 <- file.path(dir, "d1.tsv"); f2 <- file.path(dir, "d2.tsv"); out <- file.path(dir, "out")
  v1 <- .coloc_fast_write(dataset1, f1, "1"); v2 <- .coloc_fast_write(dataset2, f2, "2")
  .coloc_fast_run(c("abf", "--d1", f1, "--d2", f2, .coloc_fast_args(dataset1, 1, v1), .coloc_fast_args(dataset2, 2, v2),
                    "--p1", sprintf("%.17g", p1), "--p2", sprintf("%.17g", p2), "--p12", sprintf("%.17g", p12), "--out", out, if (exact) "--exact"))
  s <- .coloc_fast_read(paste0(out, ".summary.tsv"))
  res <- list(summary = unlist(s[1, 1:6]), results = .coloc_fast_read(paste0(out, ".results.tsv")), priors = unlist(s[1, c("p1", "p2", "p12")]))
  class(res) <- c("coloc_abf", class(res))
  res
}
coloc_fast_finemap_abf <- function(dataset, p1 = 1e-4, exact = FALSE) {
  dir <- tempfile("coloc_fast_"); dir.create(dir); on.exit(unlink(dir, recursive = TRUE))
  f <- file.path(dir, "d.tsv"); out <- file.path(dir, "out")
  v <- .coloc_fast_write(dataset, f, "")
  .coloc_fast_run(c("finemap", "--d", f, .coloc_fast_args(dataset, "", v), "--p1", sprintf("%.17g", p1), "--out", out, if (exact) "--exact"))
  .coloc_fast_read(paste0(out, ".tsv"))
}
# bf1, bf2: matrices of log Bayes factors with the variants as column names (and "null"), as coloc.bf_bf takes them
coloc_fast_bf_bf <- function(bf1, bf2, p1 = 1e-4, p2 = 1e-4, p12 = 5e-6, overlap.min = 0.5, trim_by_posterior = TRUE) {
  dir <- tempfile("coloc_fast_"); dir.create(dir); on.exit(unlink(dir, recursive = TRUE))
  wr <- function(m, f) { if (is.vector(m)) m <- matrix(m, nrow = 1, dimnames = list(NULL, names(m)))
    utils::write.table(apply(m, 2, .coloc_fast_num, simplify = FALSE) |> as.data.frame(check.names = FALSE), f, sep = "\t", quote = FALSE, row.names = FALSE) }
  f1 <- file.path(dir, "bf1.tsv"); f2 <- file.path(dir, "bf2.tsv"); out <- file.path(dir, "out")
  wr(bf1, f1); wr(bf2, f2)
  .coloc_fast_run(c("bf", "--bf1", f1, "--bf2", f2, "--p1", sprintf("%.17g", p1), "--p2", sprintf("%.17g", p2), "--p12", sprintf("%.17g", p12),
                    "--overlap-min", sprintf("%.17g", overlap.min), if (!trim_by_posterior) "--no-trim", "--out", out))
  .coloc_fast_signals(out, p1, p2, p12)
}
# As coloc::coloc.susie(dataset1, dataset2): the datasets carry their LD matrix (element LD,
# with the variants as row and column names). The two SuSiE fits are made by the susie_fast
# program: on the PATH, or options(susie_fast.bin = "/path/susie_fast"). seed is what
# set.seed() would be before the call; it matters only for credible sets of more than 100 variants.
coloc_fast_susie <- function(dataset1, dataset2, p1 = 1e-4, p2 = 1e-4, p12 = 5e-6, overlap.min = 0.5, trim_by_posterior = TRUE, seed = 1L, exact = FALSE) {
  dir <- tempfile("coloc_fast_"); dir.create(dir); on.exit(unlink(dir, recursive = TRUE))
  f1 <- file.path(dir, "d1.tsv"); f2 <- file.path(dir, "d2.tsv"); l1 <- file.path(dir, "ld1.tsv"); l2 <- file.path(dir, "ld2.tsv"); out <- file.path(dir, "out")
  v1 <- .coloc_fast_write(dataset1, f1, "1"); v2 <- .coloc_fast_write(dataset2, f2, "2")
  wr <- function(m, f) { if (is.null(m)) stop("LD required"); if (!is.matrix(m)) stop("LD must be of class matrix")
    if (nrow(m) != ncol(m)) stop("LD not square"); if (!identical(colnames(m), rownames(m))) stop("LD rownames != colnames")
    utils::write.table(as.data.frame(apply(m, 2, .coloc_fast_num, simplify = FALSE), check.names = FALSE), f, sep = "\t", quote = FALSE, row.names = FALSE) }
  wr(dataset1$LD, l1); same <- identical(dataset1$LD, dataset2$LD); if (!same) wr(dataset2$LD, l2)
  sf <- getOption("susie_fast.bin", "")
  .coloc_fast_run(c("susie", "--d1", f1, "--d2", f2, "--ld", l1, if (!same) c("--ld2", l2), .coloc_fast_args(dataset1, 1, v1), .coloc_fast_args(dataset2, 2, v2),
                    "--p1", sprintf("%.17g", p1), "--p2", sprintf("%.17g", p2), "--p12", sprintf("%.17g", p12), "--overlap-min", sprintf("%.17g", overlap.min),
                    if (!trim_by_posterior) "--no-trim", "--seed", as.character(seed), if (nzchar(sf)) c("--susie-fast", sf), "--out", out, if (exact) "--exact"))
  .coloc_fast_signals(out, p1, p2, p12)
}
