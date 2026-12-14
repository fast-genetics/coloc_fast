# What coloc 5.2.3 does with the inputs of tests/r/cases.R: the stored answer for tests/r/wrapper_test.R,
# which checks r/coloc_fast.R against it without coloc installed.
#   Rscript make_r_wrapper.R ../../tests/r        (inside the container of the original)
# Writes d1.tsv, d2.tsv (two traits on 60 variants, one shared signal) and expected.tsv. Nothing is edited by hand.
suppressPackageStartupMessages({ library(coloc); library(data.table) })
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
root <- commandArgs(TRUE)[1]
source(file.path(root, "cases.R"))
set.seed(2024); n <- 60
maf <- round(runif(n, 0.05, 0.5), 4); pos <- sort(sample.int(1e6, n)) + 1e6; snp <- paste0("rs", sample.int(9e6, n))
mk <- function(N, k) { v <- 1 / (2 * N * maf * (1 - maf)); b <- rnorm(n, 0, sqrt(v)); b[k] <- b[k] + 7 * sqrt(v[k])
  data.frame(snp = snp, position = pos, beta = signif(b, 6), varbeta = signif(v, 6), MAF = maf) }
write.table(mk(5000, 12), file.path(root, "d1.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(mk(20000, 12), file.path(root, "d2.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
b <- load_base(root); lines <- character()
add <- function(...) lines <<- c(lines, paste(..., sep = "\t"))
O <- function(a, b) coloc.abf(a, b)
for (nm in names(battery(n))) { f <- battery(n)[[nm]]
  d2 <- tryCatch(f(b$d2), error = function(e) NULL)
  add("battery", nm, outcome(O, b$d1, d2)) }
for (nm in battery_d1) { f <- battery(n)[[nm]]; add("battery_d1", nm, outcome(O, f(b$d1), b$d2)) }
# the shape of what coloc.bf_bf returns, and whether sensitivity() takes it
B <- bf_cases(b$d1$snp)
shape <- function(label, x, y) {
  r <- coloc.bf_bf(x, y)
  add("shape", label, paste0("class=", paste(class(r), collapse = ","), ";names=", paste(names(r), collapse = ","), ";null_summary=", is.null(r$summary),
      if (!is.null(r$summary)) paste0(";summary=", paste(class(r$summary), collapse = ","), ";results=", paste(class(r$results), collapse = ","), ";nrow=", nrow(r$summary), ";cols=", paste(names(r$summary), collapse = ",")) else ""))
  if (!is.null(r$summary)) for (row in seq_len(nrow(r$summary)))
    add("sensitivity", paste0(label, " row ", row), tryCatch({ suppressMessages(sensitivity(r, "H4 > 0.9", row = row, dataset1 = b$d1, dataset2 = b$d2, doplot = FALSE)); "ok" }, error = function(e) conditionMessage(e)))
  if (!is.null(r$summary)) add("numbers", label, paste(sprintf("%.12g", unlist(r$summary[, grep("^PP", names(r$summary)), with = FALSE])), collapse = " "))
}
shape("several rows", B$several_a, B$several_b); shape("one row", B$one_a, B$one_b); shape("no variant in common", B$one_a, B$other)
writeLines(c(paste("kind", "case", "outcome", sep = "\t"), lines), file.path(root, "expected.tsv"))
cat("coloc", as.character(packageVersion("coloc")), "R", as.character(getRversion()), "\n")
