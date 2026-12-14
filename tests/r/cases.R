# The inputs of the R tests: used by validation/golden/make_r_wrapper.R (which runs coloc 5.2.3 on them
# and stores what it does in expected.tsv) and by wrapper_test.R (which runs r/coloc_fast.R on them).
# `base` is the list coloc takes; each case changes the second dataset.
load_base <- function(dir) {
  rd <- function(f, type, N) { t <- utils::read.delim(file.path(dir, f), stringsAsFactors = FALSE)
    list(snp = t$snp, position = t$position, beta = t$beta, varbeta = t$varbeta, MAF = t$MAF, N = N, type = type) }
  list(d1 = rd("d1.tsv", "quant", 5000), d2 = rd("d2.tsv", "quant", 20000))
}
battery <- function(n) list(
  "valid input" = function(d) d,
  "varbeta scalar" = function(d) { d$varbeta <- d$varbeta[1]; d },
  "beta scalar" = function(d) { d$beta <- d$beta[1]; d },
  "MAF scalar" = function(d) { d$MAF <- d$MAF[1]; d },
  "position scalar" = function(d) { d$position <- d$position[1]; d },
  "snp scalar" = function(d) { d$snp <- d$snp[1]; d },
  "varbeta of half the length" = function(d) { d$varbeta <- d$varbeta[1:(n / 2)]; d },
  "varbeta of length 2" = function(d) { d$varbeta <- d$varbeta[1:2]; d },
  "varbeta one short" = function(d) { d$varbeta <- d$varbeta[-1]; d },
  "MAF one long" = function(d) { d$MAF <- c(d$MAF, 0.3); d },
  "snp as factor" = function(d) { d$snp <- factor(d$snp); d },
  "duplicated snp" = function(d) { d$snp[2] <- d$snp[1]; d },
  "NA in beta" = function(d) { d$beta[3] <- NA; d },
  "NA in snp" = function(d) { d$snp[3] <- NA; d },
  "NA in varbeta" = function(d) { d$varbeta[3] <- NA; d },
  "MAF 0" = function(d) { d$MAF[3] <- 0; d },
  "MAF 1" = function(d) { d$MAF[3] <- 1; d },
  "MAF as text" = function(d) { d$MAF <- as.character(d$MAF); d },
  "beta as text" = function(d) { d$beta <- as.character(d$beta); d },
  "varbeta as text" = function(d) { d$varbeta <- as.character(d$varbeta); d },
  "type invalid" = function(d) { d$type <- "binary"; d },
  "type missing" = function(d) { d$type <- NULL; d },
  "snp missing" = function(d) { d$snp <- NULL; d },
  "varbeta missing" = function(d) { d$varbeta <- NULL; d },
  "varbeta negative" = function(d) { d$varbeta[3] <- -abs(d$varbeta[3]); d },
  "N missing" = function(d) { d$N <- NULL; d },
  "N vector of length 3" = function(d) { d$N <- c(15000, 20000, 25000); d },
  "N vector of length 7 (not a divisor)" = function(d) { d$N <- c(15000, 20000, 25000, 18000, 22000, 19000, 21000); d },
  "N vector of the length of the data" = function(d) { d$N <- rep(c(15000, 25000), length.out = n); d },
  "sdY vector of length 2" = function(d) { d$sdY <- c(1, 2); d },
  "sdY given" = function(d) { d$sdY <- 1; d },
  "type cc, s missing" = function(d) { d$type <- "cc"; d },
  "type cc, s 1.5" = function(d) { d$type <- "cc"; d$s <- 1.5; d },
  "type cc, s vector" = function(d) { d$type <- "cc"; d$s <- c(0.3, 0.4); d },
  "dataset is a vector" = function(d) c(1, 2, 3),
  "extra element" = function(d) { d$foo <- 1:3; d }
)
# The same case on the first dataset, for the two that matter most.
battery_d1 <- c("varbeta scalar", "snp as factor", "valid input")
outcome <- function(f, a, b) {
  r <- withCallingHandlers(tryCatch(suppressMessages(f(a, b)), error = function(e) "reject"), warning = function(w) invokeRestart("muffleWarning"))
  if (identical(r, "reject")) return("reject")
  sprintf("accept nsnps=%d H4=%.12g", as.integer(r$summary[["nsnps"]]), r$summary[["PP.H4.abf"]])
}
# Matrices of log Bayes factors (one row per credible set; the variants and "null" as names).
bf_cases <- function(snps) {
  mk <- function(rows, peaks, seed) { set.seed(seed); m <- matrix(rnorm(rows * length(snps), 0, 0.3), rows, length(snps), dimnames = list(NULL, snps))
    for (i in seq_len(rows)) m[i, peaks[i]] <- 8 + i; cbind(m, null = 0) }
  list(several_a = mk(3, c(5, 20, 40), 11), several_b = mk(3, c(5, 21, 40), 12),
       one_a = mk(1, 7, 13), one_b = mk(1, 7, 14),
       other = { m <- mk(1, 1, 15); colnames(m) <- c(paste0("zz", seq_along(snps)), "null"); m })
}
