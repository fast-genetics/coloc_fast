# r/coloc_fast.R against what coloc 5.2.3 did on the same inputs (tests/r/expected.tsv, made by
# validation/golden/make_r_wrapper.R in the container of the original). coloc itself is not needed;
# where it is installed, sensitivity() is called on the results as well.
#   Rscript wrapper_test.R PATH_TO_coloc_fast TESTS_R_DIR
a <- commandArgs(TRUE); options(coloc_fast.bin = a[1]); dir <- a[2]
source(file.path(dir, "..", "..", "r", "coloc_fast.R")); source(file.path(dir, "cases.R"))
ex <- utils::read.delim(file.path(dir, "expected.tsv"), stringsAsFactors = FALSE, quote = "")
b <- load_base(dir); n <- length(b$d1$snp); fails <- character()
fail <- function(...) { m <- paste0(...); cat("FAIL:", m, "\n"); fails <<- c(fails, m) }
want <- function(kind, case) ex$outcome[ex$kind == kind & ex$case == case]
W <- function(a, b) coloc_fast_abf(a, b, exact = TRUE)
# deliberate difference: coloc recycles a vector sdY over the variants; the program takes one number
different <- "sdY vector of length 2"

# 1. the bad inputs: the same decision as coloc, and the same numbers where it accepts
for (nm in names(battery(n))) {
  d2 <- battery(n)[[nm]](b$d2); got <- outcome(W, b$d1, d2); w <- want("battery", nm)
  if (nm %in% different) { if (got != "reject") fail(nm, ": expected the documented rejection, got ", got); next }
  if (!identical(sub(" .*", "", got), sub(" .*", "", w))) fail(nm, ": coloc: ", w, "; here: ", got)
  else if (got != w) { g <- as.numeric(sub(".*H4=", "", got)); e <- as.numeric(sub(".*H4=", "", w)); if (abs(g - e) > 1e-9) fail(nm, ": coloc ", w, "; here ", got) }
}
for (nm in battery_d1) { got <- outcome(W, battery(n)[[nm]](b$d1), b$d2); w <- want("battery_d1", nm)
  if (sub(" .*", "", got) != sub(" .*", "", w)) fail(nm, " (dataset 1): coloc: ", w, "; here: ", got) }
# the message of the length check is coloc's
m <- tryCatch({ W(b$d1, battery(n)[["varbeta scalar"]](b$d2)); "accepted" }, error = function(e) conditionMessage(e))
if (!grepl("dataset 2: lengths of inputs don't match", m, fixed = TRUE)) fail("message of the length check: ", m)

# 2. what coloc_fast_bf_bf returns, and sensitivity() on it
B <- bf_cases(b$d1$snp)
has_dt <- requireNamespace("data.table", quietly = TRUE); has_coloc <- requireNamespace("coloc", quietly = TRUE)
shape <- function(label, x, y) {
  r <- coloc_fast_bf_bf(x, y); w <- want("shape", label)
  got <- paste0("class=", paste(class(r), collapse = ","), ";names=", paste(names(r), collapse = ","), ";null_summary=", is.null(r$summary),
    if (!is.null(r$summary)) paste0(";summary=", paste(class(r$summary), collapse = ","), ";results=", paste(class(r$results), collapse = ","), ";nrow=", nrow(r$summary), ";cols=", paste(names(r$summary), collapse = ",")) else "")
  if (!has_dt) { got <- gsub("data.table,data.frame", "data.frame", got, fixed = TRUE); w <- gsub("data.table,data.frame", "data.frame", w, fixed = TRUE) }
  if (got != w) fail(label, ": coloc ", w, "; here ", got)
  if (!is.null(r$summary)) {
    wn <- as.numeric(strsplit(want("numbers", label), " ")[[1]]); gn <- as.numeric(unlist(as.data.frame(r$summary)[, grep("^PP", names(r$summary))]))
    if (length(wn) != length(gn) || max(abs(wn - gn)) > 1e-9) fail(label, ": posteriors differ from coloc")
    if (has_coloc) for (row in seq_len(nrow(r$summary))) {
      s <- tryCatch({ suppressMessages(coloc::sensitivity(r, "H4 > 0.9", row = row, dataset1 = b$d1, dataset2 = b$d2, doplot = FALSE)); "ok" }, error = function(e) conditionMessage(e))
      if (s != want("sensitivity", paste0(label, " row ", row))) fail(label, " row ", row, ": sensitivity(): ", s)
    }
  }
}
shape("several rows", B$several_a, B$several_b); shape("one row", B$one_a, B$one_b); shape("no variant in common", B$one_a, B$other)

if (length(fails)) { cat(length(fails), "failed\n"); quit(status = 1) }
cat("r/coloc_fast.R agrees with coloc 5.2.3 on", nrow(ex), "stored outcomes", if (has_coloc) "(sensitivity() run)" else "(coloc not installed: sensitivity() not run)", "\n")
