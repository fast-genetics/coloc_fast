# From the repo root in the pinned original container:
# Rscript validation/golden/make_bf_cli.R
stopifnot(packageVersion("coloc") == "5.2.3", getRversion() == "4.3.3")
setwd("tests/bf_cli")
# One held-out decimal that rounds differently in fread, and its neighbour.
writeLines(c("a\tb", "10.927454\t10", "10.927455\t10"), "signals.tsv")
writeLines(c("a\tb", "0\t0"), "flat.tsv")
read <- function(f) as.matrix(data.table::fread(f, header = TRUE))
signals <- read("signals.tsv")
flat <- read("flat.tsv")
# The second row of the per-variant table contains the probabilities for b.
row <- function(x) sprintf("%.17g", as.numeric(as.data.frame(x$results)[2, -1]))
writeLines(c(paste(row(coloc::finemap.bf(signals)), collapse = "\t"),
             paste(row(coloc::coloc.bf_bf(flat, signals)), collapse = "\t"),
             paste(row(coloc::coloc.bf_bf(signals, flat)), collapse = "\t")), "expected.tsv")

# Exercise the same decimal conversion outside the matrix reader.
writeLines(c("snp\tbeta\tvarbeta", "a\t10.927454\t1", "b\t10.927455\t1"), "abf.tsv")
d <- as.list(data.table::fread("abf.tsv"))
d$type <- "cc"
abf <- coloc::coloc.abf(d, d)
writeLines(sprintf("%.17g", abf$results$z.df1), "z.tsv")
