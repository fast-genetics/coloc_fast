# Builds the bundled answer key (tier 1): small synthetic inputs and what the pinned original
# (coloc 5.2.3 in R 4.3.3, see container/original) returns on them, for `cargo test` and
# `selftest` to check the port without R.
#   Rscript make_golden.R ../../tests/golden [abf|errors|finemap|bf|sens|susie|collate]...
# Run inside the container of the original. Nothing in tests/golden is edited by hand.
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "lib.R"))
a <- commandArgs(TRUE); root <- a[1]
parts <- if (length(a) > 1) a[-1] else c("abf", "errors", "finemap", "bf", "sens", "susie", "collate")
dir.create(root, showWarnings = FALSE, recursive = TRUE)
pdf(NULL)

# ---- two traits on n variants ---------------------------------------------------------------
# names: how the variants are called (the order of merge() depends on it)
snp_names <- function(n, style, seed) {
  set.seed(seed + 77)
  pos <- sort(sample.int(5e6, n)) + 1e6
  al <- c("A", "C", "G", "T")
  nm <- switch(style,
    rs = paste0("rs", sample.int(9e6, n)),
    seq = paste0("rs", seq_len(n)),
    chrpos = paste0("chr7:", pos, ":", sample(al, n, TRUE), ":", sample(al, n, TRUE)),
    under = paste0("7_", pos, "_", sample(al, n, TRUE), "_", sample(al, n, TRUE)),
    mixed = paste0(sample(c("rs", "RS", "Rs", "ss", "chr", "Chr", "kgp-", "exm_", "AFFX.", "1:", "X"), n, TRUE), sample.int(99999, n),
                   sample(c("", "", "_A", "_a", "-T", ":G", ".1", " b", ",2", ";3"), n, TRUE)),
    stop("style"))
  nm <- make.unique(nm, sep = "~")
  list(snp = nm, position = pos)
}
# kind: what the association looks like
traits <- function(n, seed, kind = "shared", style = "rs", N = c(5000, 20000), sdY = c(1, 1), s = c(0.3, 0.2)) {
  nm <- snp_names(n, style, seed); set.seed(seed)
  maf <- runif(n, 0.01, 0.5)
  c1 <- sample.int(n, 1); c2 <- if (kind == "distinct") sample(setdiff(seq_len(n), c1), 1) else c1
  mk <- function(k, causal, strength) {
    v <- sdY[k]^2 / (2 * N[k] * maf * (1 - maf))
    b <- rnorm(n, 0, sqrt(v))
    if (kind != "null") b[causal] <- b[causal] + strength * sqrt(v[causal])
    data.frame(snp = nm$snp, position = nm$position, beta = r6(b), varbeta = r6(v), MAF = r6(maf),
               pvalues = r6(pmax(2 * pnorm(-abs(b / sqrt(v))), 1e-300)), stringsAsFactors = FALSE)
  }
  st <- switch(kind, weak = c(3, 2.5), strong = c(40, 60), extreme = c(200, 350), c(7, 6))
  list(d1 = mk(1, c1, st[1]), d2 = mk(2, c2, st[2]))
}
# the list coloc takes, from a table read back from its file and the arguments of the call
dataset <- function(tab, cols, type, N = NULL, s = NULL, sdY = NULL) {
  cols <- strsplit(cols, ",", fixed = TRUE)[[1]]
  d <- lapply(cols, function(cn) tab[[cn]]); names(d) <- cols
  if (!is.null(type)) d$type <- type
  if (!is.null(N)) d$N <- N
  if (!is.null(s)) d$s <- s
  if (!is.null(sdY)) d$sdY <- sdY
  d
}
arg <- function(...) { v <- list(...); v <- v[!vapply(v, is.null, TRUE)]; paste0(names(v), "=", vapply(v, function(x) format(x, digits = 17), ""), collapse = ";") }
quiet <- function(expr) { val <- NULL; capture.output(val <- expr); val }

# One case: two tables and a list of calls. spec: list(name = list(fn, cols1, type1, N1, s1, sdY1, cols2, ..., p1, p2, p12, common_maf))
abf_case <- function(name, tr, specs, edit = NULL) {
  dir <- new_case(root, name)
  if (!is.null(edit)) tr <- edit(tr)
  t1 <- write_input(tr$d1, file.path(dir, "d1.tsv")); t2 <- write_input(tr$d2, file.path(dir, "d2.tsv"))
  calls <- list()
  for (nm in names(specs)) { sp <- specs[[nm]]
    D1 <- dataset(t1, sp$cols1, sp$type1, sp$N1, sp$s1, sp$sdY1)
    pri <- sp[intersect(names(sp), c("p1", "p2", "p12"))]
    if (sp$fn == "coloc.abf") {
      D2 <- dataset(t2, sp$cols2, sp$type2, sp$N2, sp$s2, sp$sdY2)
      maf <- if (isTRUE(sp$common_maf)) t1$MAF else NULL
      lines <- run_original(nm, quiet(do.call(coloc.abf, c(list(dataset1 = D1, dataset2 = D2, MAF = maf), pri))))
    } else if (sp$fn == "finemap.abf") {
      lines <- run_original(nm, quiet(do.call(finemap.abf, c(list(dataset = D1), pri))))
    } else if (sp$fn == "check_dataset") {
      lines <- run_original(nm, check_dataset(D1, suffix = 1))
    } else if (sp$fn == "sensitivity") {
      D2 <- dataset(t2, sp$cols2, sp$type2, sp$N2, sp$s2, sp$sdY2)
      obj <- suppressWarnings(quiet(do.call(coloc.abf, c(list(dataset1 = D1, dataset2 = D2), pri))))
      lines <- run_original(nm, sensitivity(obj, rule = sp$rule, doplot = FALSE))
    } else stop(sp$fn)
    writeLines(lines, file.path(dir, "expected", paste0(nm, ".txt")))
    keep <- sp[setdiff(names(sp), "fn")]; keep$common_maf <- if (isTRUE(sp$common_maf)) 1 else NULL
    calls[[nm]] <- list(fn = sp$fn, args = do.call(arg, keep))
  }
  save_calls(dir, calls)
}
BV <- "snp,position,beta,varbeta"; BVM <- "snp,position,beta,varbeta,MAF"; PV <- "snp,position,pvalues,MAF"
qq <- function(...) utils::modifyList(list(fn = "coloc.abf", cols1 = BV, type1 = "quant", sdY1 = 1, cols2 = BV, type2 = "quant", sdY2 = 1), list(...))

if ("abf" %in% parts) {
  i <- 0
  for (kind in c("shared", "distinct", "null", "weak", "strong", "extreme")) for (style in c("rs", "chrpos", "mixed")) { i <- i + 1
    abf_case(sprintf("abf_%s_%s", kind, style), traits(c(40, 90, 200)[1 + i %% 3], 100 + i, kind, style), list(
      sdy = qq(),
      sdy_other = qq(sdY1 = 1.7, sdY2 = 0.4),
      est = qq(cols1 = BVM, sdY1 = NULL, N1 = 5000, cols2 = BVM, sdY2 = NULL, N2 = 20000),
      cc = qq(type1 = "cc", sdY1 = NULL, s1 = 0.3, type2 = "cc", sdY2 = NULL, s2 = 0.2),
      quant_cc = qq(type2 = "cc", sdY2 = NULL),
      pval = qq(cols1 = PV, sdY1 = NULL, N1 = 5000, cols2 = PV, sdY2 = NULL, N2 = 20000),
      pval_cc = qq(cols1 = PV, type1 = "cc", sdY1 = NULL, N1 = 5000, s1 = 0.3, cols2 = PV, type2 = "cc", sdY2 = NULL, N2 = 20000, s2 = 0.2),
      pval_beta = qq(cols1 = PV, sdY1 = NULL, N1 = 5000),
      priors = qq(p1 = 1e-3, p2 = 1e-5, p12 = 1e-6),
      priors_equal = qq(p1 = 1e-4, p2 = 1e-4, p12 = 1e-4),
      nopos = qq(cols1 = "snp,beta,varbeta", cols2 = "snp,beta,varbeta"),
      pos_one = qq(cols2 = "snp,beta,varbeta"),
      common_maf = qq(cols1 = "snp,beta,varbeta", sdY1 = NULL, N1 = 5000, cols2 = "snp,pvalues", sdY2 = NULL, N2 = 20000, common_maf = TRUE)))
  }
  # the two tables do not hold the same variants, nor in the same order
  for (style in c("rs", "seq", "chrpos", "under", "mixed")) {
    abf_case(paste0("abf_overlap_", style), traits(300, 200 + nchar(style), "shared", style), list(sdy = qq(), pval = qq(cols1 = PV, sdY1 = NULL, N1 = 5000, cols2 = PV, sdY2 = NULL, N2 = 20000), nopos = qq(cols1 = "snp,beta,varbeta", cols2 = "snp,beta,varbeta")),
      edit = function(tr) { set.seed(5); tr$d1 <- tr$d1[sample(nrow(tr$d1), 240), ]; tr$d2 <- tr$d2[sample(nrow(tr$d2), 210), ]; tr })
  }
  # positions: the join is on name and position together
  abf_case("abf_position_differs", traits(120, 301, "shared", "rs"), list(sdy = qq(), pos_one = qq(cols1 = "snp,beta,varbeta")),
    edit = function(tr) { tr$d2$position[c(3, 40, 77)] <- tr$d2$position[c(3, 40, 77)] + 1L; tr })
  abf_case("abf_position_double", traits(120, 302, "shared", "seq"), list(sdy = qq()),
    edit = function(tr) { p <- c(1e5, 2e5, 123456, 1e15, 1e6, 3e5 + 0.5, 100000 * (7:120)); tr$d1$position <- p; tr$d2$position <- p; tr })
  # very large regions: the priors are adjusted
  abf_case("abf_large", traits(10050, 303, "shared", "rs"), list(sdy = qq(cols1 = "snp,beta,varbeta", cols2 = "snp,beta,varbeta"), p12_big = qq(cols1 = "snp,beta,varbeta", cols2 = "snp,beta,varbeta", p12 = 1e-4)))
  # few variants
  for (n in c(1, 2, 3)) abf_case(paste0("abf_n", n), traits(40, 310 + n, "shared", "rs"), list(sdy = qq(), est = qq(cols1 = BVM, sdY1 = NULL, N1 = 5000, cols2 = BVM, sdY2 = NULL, N2 = 20000)),
    edit = function(tr) { tr$d1 <- tr$d1[seq_len(n), ]; tr$d2 <- tr$d2[rev(seq_len(n)), ]; tr })
  # unusual numbers
  abf_case("abf_numbers", traits(80, 320, "shared", "rs"), list(sdy = qq(), cc = qq(type1 = "cc", sdY1 = NULL, type2 = "cc", sdY2 = NULL),
      pval = qq(cols1 = PV, sdY1 = NULL, N1 = 5000, cols2 = PV, sdY2 = NULL, N2 = 20000), est = qq(cols1 = BVM, sdY1 = NULL, N1 = 5000, cols2 = BVM, sdY2 = NULL, N2 = 20000)),
    edit = function(tr) { tr$d1$beta[1:3] <- c(0, 1e-300, -1e150); tr$d1$varbeta[4:6] <- c(1e-300, 1e300, 1e-12)
      tr$d1$MAF[7:9] <- c(1e-9, 0.5, 0.999999); tr$d1$pvalues[10:13] <- c(1e-300, 1, 0.999999, 4.94066e-324); tr$d2$pvalues[1:2] <- c(1e-320, 1e-10); tr })
  # the size of the smallest p-value decides a warning and its text
  for (k in 1:6) abf_case(paste0("abf_minp", k), traits(50, 330 + k, "null", "rs"), list(sdy = qq(), pval = qq(cols1 = PV, sdY1 = NULL, N1 = 5000, cols2 = PV, sdY2 = NULL, N2 = 20000)),
    edit = function(tr) { m <- c(0.0123457, 3.45679e-05, 0.5, 1, 1.00001e-06, 9.99999e-07)[k]
      for (j in 1:2) { d <- tr[[j]]; d$pvalues <- pmax(d$pvalues, m); z <- qnorm(d$pvalues / 2, lower.tail = FALSE); d$beta <- r6(sign(d$beta) * z * sqrt(d$varbeta)); tr[[j]] <- d }; tr })
}

if ("errors" %in% parts) {
  bad <- list(
    na_beta = function(tr) { tr$d1$beta[5] <- NA; tr }, na_varbeta = function(tr) { tr$d2$varbeta[2] <- NA; tr },
    na_snp = function(tr) { tr$d1$snp[3] <- NA; tr }, na_position = function(tr) { tr$d1$position[3] <- NA; tr },
    dup_snp = function(tr) { tr$d1$snp[9] <- tr$d1$snp[2]; tr }, dup_snp2 = function(tr) { tr$d2$snp[9] <- tr$d2$snp[2]; tr },
    maf_zero = function(tr) { tr$d1$MAF[4] <- 0; tr }, maf_one = function(tr) { tr$d2$MAF[4] <- 1; tr }, maf_neg = function(tr) { tr$d1$MAF[4] <- -0.1; tr },
    p_zero = function(tr) { tr$d1$pvalues[6] <- 0; tr }, p_neg = function(tr) { tr$d2$pvalues[6] <- -0.5; tr }, p_above_one = function(tr) { tr$d1$pvalues[6] <- 1.5; tr },
    varbeta_neg = function(tr) { tr$d1$varbeta[6] <- -1e-4; tr }, varbeta_zero = function(tr) { tr$d1$varbeta[6] <- 0; tr },
    no_common = function(tr) { tr$d2$snp <- paste0("x", tr$d2$snp); tr }, inf_beta = function(tr) { tr$d1$beta[2] <- Inf; tr })
  for (nm in names(bad)) abf_case(paste0("err_", nm), traits(30, 400, "shared", "rs"), list(
      sdy = qq(), est = qq(cols1 = BVM, sdY1 = NULL, N1 = 5000, cols2 = BVM, sdY2 = NULL, N2 = 20000),
      pval = qq(cols1 = PV, sdY1 = NULL, N1 = 5000, cols2 = PV, sdY2 = NULL, N2 = 20000), fm = list(fn = "finemap.abf", cols1 = BVM, type1 = "quant", N1 = 5000)), edit = bad[[nm]])
  # what is asked of the arguments
  abf_case("err_arguments", traits(30, 401, "shared", "rs"), list(
    no_type = qq(type1 = NULL), bad_type = qq(type2 = "binary"), no_sdy = qq(sdY1 = NULL), no_sdy_maf_only = qq(cols1 = BVM, sdY1 = NULL),
    no_snp = qq(cols1 = "beta,varbeta"), no_snp_both = qq(cols1 = "beta,varbeta", cols2 = "beta,varbeta"),
    p_no_maf = qq(cols1 = "snp,pvalues", sdY1 = NULL, N1 = 5000), p_no_n = qq(cols1 = PV, sdY1 = NULL), p_n_zero = qq(cols1 = PV, sdY1 = NULL, N1 = 0),
    p_cc_no_s = qq(cols1 = PV, type1 = "cc", sdY1 = NULL, N1 = 5000), s_zero = qq(type1 = "cc", sdY1 = NULL, s1 = 0), s_one = qq(type1 = "cc", sdY1 = NULL, s1 = 1),
    s_given_quant = qq(s1 = 0.4), n_negative_est = qq(cols1 = BVM, sdY1 = NULL, N1 = -5),
    p1_zero = qq(p1 = 0), p12_above = qq(p12 = 1e-3), p_one = qq(p1 = 1, p2 = 1, p12 = 1), sdy_zero = qq(sdY1 = 0), sdy_negative = qq(sdY1 = -1),
    beta_only = qq(cols1 = "snp,beta", sdY1 = NULL, N1 = 5000), lengths = qq(cols1 = "snp,beta,varbeta", cols2 = "snp,beta,varbeta,MAF"),
    check_ok = list(fn = "check_dataset", cols1 = BVM, type1 = "quant", N1 = 5000), check_p = list(fn = "check_dataset", cols1 = PV, type1 = "cc", N1 = 5000, s1 = 0.2)))
}

if ("finemap" %in% parts) {
  for (kind in c("shared", "null", "strong", "extreme")) abf_case(paste0("finemap_", kind), traits(200, 500 + nchar(kind), kind, "rs"), list(
    sdy = list(fn = "finemap.abf", cols1 = BV, type1 = "quant", sdY1 = 1), est = list(fn = "finemap.abf", cols1 = BVM, type1 = "quant", N1 = 5000),
    cc = list(fn = "finemap.abf", cols1 = BV, type1 = "cc"), pval = list(fn = "finemap.abf", cols1 = PV, type1 = "quant", N1 = 5000),
    pval_cc = list(fn = "finemap.abf", cols1 = PV, type1 = "cc", N1 = 5000, s1 = 0.3), prior = list(fn = "finemap.abf", cols1 = BV, type1 = "quant", sdY1 = 1, p1 = 1e-3),
    nopos = list(fn = "finemap.abf", cols1 = "snp,beta,varbeta", type1 = "quant", sdY1 = 2)))
  abf_case("finemap_large", traits(10050, 510, "shared", "rs"), list(sdy = list(fn = "finemap.abf", cols1 = "snp,beta,varbeta", type1 = "quant", sdY1 = 1)))
}

if ("sens" %in% parts) {
  i <- 0
  for (kind in c("shared", "distinct", "null", "strong")) { i <- i + 1
    abf_case(paste0("sens_", kind), traits(150, 600 + i, kind, "rs"), list(
      h4 = utils::modifyList(qq(), list(fn = "sensitivity", rule = "H4 > 0.5")), h4_h3 = utils::modifyList(qq(), list(fn = "sensitivity", rule = "H4 > 3*H3 & H0 < 0.1")),
      h3 = utils::modifyList(qq(p1 = 1e-3, p2 = 1e-5, p12 = 1e-6), list(fn = "sensitivity", rule = "H3 > 0.8 | H4 > 0.8")),
      sum = utils::modifyList(qq(p12 = 5e-6), list(fn = "sensitivity", rule = "H3 + H4 >= 0.9")), norule = utils::modifyList(qq(), list(fn = "sensitivity", rule = ""))))
  }
}

# ---- log Bayes factors of two fits: coloc.bf_bf and finemap.bf -------------------------------------
bf_matrix <- function(L, n, seed, names, null = TRUE, peak = 12) {
  set.seed(seed); m <- matrix(rnorm(L * n, 0, 1), L, n)
  for (l in seq_len(L)) { c0 <- sample.int(n, 1); k <- max(1, c0 - 2):min(n, c0 + 2); m[l, k] <- m[l, k] + peak * exp(-abs(k - c0)) }
  m <- matrix(r6(m), L, n); colnames(m) <- names
  if (null) m <- cbind(m, null = 0)
  m
}
bf_case <- function(name, b1, b2, specs) {
  dir <- new_case(root, name)
  wr <- function(m, f) { d <- as.data.frame(m, check.names = FALSE); back <- write_input(d, file.path(dir, f)); mm <- as.matrix(back); colnames(mm) <- colnames(m); mm }
  m1 <- wr(b1, "bf1.tsv"); m2 <- wr(b2, "bf2.tsv"); calls <- list()
  for (nm in names(specs)) { sp <- specs[[nm]]
    v <- function(x, m) if (is.character(x)) { set.seed(nchar(x)); r6(runif(sum(colnames(m) != "null"), 1e-5, 2e-4)) } else x
    pr <- sp[intersect(names(sp), c("p1", "p2", "p12", "overlap.min", "trim_by_posterior"))]
    if (!is.null(pr$p1)) pr$p1 <- v(pr$p1, m1); if (!is.null(pr$p2)) pr$p2 <- v(pr$p2, m2); if (!is.null(pr$p12)) pr$p12 <- v(pr$p12, m1)
    x1 <- if (isTRUE(sp$vector1)) m1[1, ] else m1; x2 <- if (isTRUE(sp$vector2)) m2[1, ] else m2
    lines <- if (sp$fn == "coloc.bf_bf") run_original(nm, quiet(do.call(coloc.bf_bf, c(list(bf1 = x1, bf2 = x2), pr))))
             else run_original(nm, quiet(do.call(finemap.bf, c(list(bf1 = x1), pr["p1"][!is.null(pr$p1)]))))
    writeLines(lines, file.path(dir, "expected", paste0(nm, ".txt")))
    calls[[nm]] <- list(fn = sp$fn, args = do.call(arg, lapply(sp[setdiff(names(sp), "fn")], function(x) if (is.logical(x)) as.integer(x) else x)))
  }
  save_calls(dir, calls)
}
if ("bf" %in% parts) {
  bb <- function(...) utils::modifyList(list(fn = "coloc.bf_bf"), list(...))
  sp <- list(default = bb(), priors = bb(p1 = 1e-3, p2 = 1e-5, p12 = 1e-6), overlap = bb(overlap.min = 0.9), overlap0 = bb(overlap.min = 0), notrim = bb(trim_by_posterior = FALSE),
             vec1 = bb(vector1 = TRUE), vec12 = bb(vector1 = TRUE, vector2 = TRUE), pvec = bb(p1 = "v1", p2 = "v22"), pvec12 = bb(p1 = "v1", p2 = "v22", p12 = "v333"),
             fm = list(fn = "finemap.bf"), fm_prior = list(fn = "finemap.bf", p1 = 1e-3), fm_vec = list(fn = "finemap.bf", vector1 = TRUE))
  nm <- snp_names(120, "rs", 700)$snp
  bf_case("bf_same_snps", bf_matrix(3, 120, 701, nm), bf_matrix(2, 120, 702, nm), sp)
  bf_case("bf_one_one", bf_matrix(1, 120, 703, nm), bf_matrix(1, 120, 704, nm), sp)
  bf_case("bf_many", bf_matrix(10, 120, 705, nm), bf_matrix(10, 120, 706, nm), sp[c("default", "overlap", "notrim", "fm")])
  bf_case("bf_no_null", bf_matrix(3, 120, 707, nm, null = FALSE), bf_matrix(2, 120, 708, nm, null = FALSE), sp)
  bf_case("bf_null_one", bf_matrix(3, 120, 709, nm), bf_matrix(2, 120, 710, nm, null = FALSE), sp)
  set.seed(9); k1 <- sort(sample(120, 90)); k2 <- sample(120, 80)
  bf_case("bf_overlap", bf_matrix(3, 90, 711, nm[k1]), bf_matrix(2, 80, 712, nm[k2]), sp[setdiff(names(sp), "pvec12")])
  bf_case("bf_overlap_small", bf_matrix(3, 60, 713, nm[1:60], peak = 30), bf_matrix(2, 60, 714, nm[55:114], peak = 30), sp[c("default", "overlap", "overlap0", "notrim", "priors")])
  bf_case("bf_no_overlap", bf_matrix(2, 50, 715, nm[1:50]), bf_matrix(2, 50, 716, nm[61:110]), sp[c("default", "notrim", "fm")])
  bf_case("bf_flat", { m <- bf_matrix(2, 40, 717, nm[1:40]); m[1, ] <- 0; m }, { m <- bf_matrix(2, 40, 718, nm[1:40]); m[2, 1:40] <- 5; m }, sp[c("default", "notrim", "fm")])
  bf_case("bf_extreme", bf_matrix(2, 40, 719, nm[1:40], peak = 2000), bf_matrix(2, 40, 720, nm[1:40], peak = 800), sp[c("default", "notrim", "priors", "fm")])
  bf_case("bf_negative", bf_matrix(2, 40, 721, nm[1:40], peak = -50), bf_matrix(2, 40, 722, nm[1:40], peak = 0), sp[c("default", "notrim", "fm")])
}

# ---- coloc.susie: two traits with their LD matrix; the SuSiE fits are part of the call ---------------
susie_traits <- function(p, n, seed, causal1, causal2, effect = 0.35, ld = 0.75) {
  set.seed(seed)
  h <- matrix(rbinom(2 * n * p, 1, 0.3), 2 * n, p)                    # haplotypes with LD between neighbours
  for (j in 2:p) { keep <- runif(2 * n) < ld; h[keep, j] <- h[keep, j - 1] }
  flip <- runif(p) < 0.3; h[, flip] <- 1 - h[, flip]
  G <- h[seq_len(n), ] + h[n + seq_len(n), ]
  G <- G[, apply(G, 2, sd) > 0, drop = FALSE]; p <- ncol(G)
  snp <- paste0("rs", 1000 + seq_len(p))
  stat <- function(causal, eff) {
    y <- rnorm(n); for (cc in causal[causal <= p]) y <- y + eff * scale(G[, cc])[, 1]
    b <- apply(G, 2, function(g) cov(g, y) / var(g)); r <- apply(G, 2, function(g) cor(g, y))
    v <- var(y) * (1 - r^2) / ((n - 2) * apply(G, 2, var))
    data.frame(snp = snp, position = 5000L + 10L * seq_len(p), beta = r6(b), varbeta = r6(v), MAF = r6(pmin(colMeans(G) / 2, 1 - colMeans(G) / 2)), stringsAsFactors = FALSE)
  }
  LD <- cor(G); LD <- matrix(r6(LD), p, p); diag(LD) <- 1; dimnames(LD) <- list(snp, snp)
  list(d1 = stat(causal1, effect), d2 = stat(causal2, effect), LD = LD, n = n)
}
susie_case <- function(name, tr, specs) {
  dir <- new_case(root, name)
  t1 <- write_input(tr$d1, file.path(dir, "d1.tsv")); t2 <- write_input(tr$d2, file.path(dir, "d2.tsv"))
  ld <- as.matrix(write_input(as.data.frame(tr$LD, check.names = FALSE), file.path(dir, "ld.tsv"))); dimnames(ld) <- dimnames(tr$LD)
  calls <- list()
  for (nm in names(specs)) { sp <- specs[[nm]]
    D1 <- c(dataset(t1, "snp,position,beta,varbeta,MAF", sp$type1, sp$N1, sp$s1, sp$sdY1), list(LD = ld))
    D2 <- c(dataset(t2, "snp,position,beta,varbeta,MAF", sp$type2, sp$N2, sp$s2, sp$sdY2), list(LD = ld))
    if (isTRUE(sp$shuffle)) { o <- rev(seq_len(nrow(t2))); for (e in c("snp", "position", "beta", "varbeta", "MAF")) D2[[e]] <- D2[[e]][o] }
    pri <- sp[intersect(names(sp), c("p1", "p2", "p12", "overlap.min", "trim_by_posterior"))]
    set.seed(sp$seed)
    sa <- list(); if (!is.null(sp$maxit)) sa$maxit <- sp$maxit; if (!is.null(sp$norepeat)) sa$repeat_until_convergence <- FALSE
    if (length(sa)) pri$susie.args <- sa
    lines <- run_original(nm, quiet(do.call(coloc.susie, c(list(dataset1 = D1, dataset2 = D2), pri))))
    writeLines(lines, file.path(dir, "expected", paste0(nm, ".txt")))
    calls[[nm]] <- list(fn = "coloc.susie", seed = sp$seed, args = do.call(arg, lapply(sp[setdiff(names(sp), c("fn", "seed"))], function(x) if (is.logical(x)) as.integer(x) else x)))
  }
  save_calls(dir, calls)
}
if ("susie" %in% parts) {
  ss <- function(...) utils::modifyList(list(type1 = "quant", N1 = 400, type2 = "quant", N2 = 400, seed = 1), list(...))
  sp <- list(default = ss(), priors = ss(p1 = 1e-3, p2 = 1e-5, p12 = 1e-6), notrim = ss(trim_by_posterior = FALSE), overlap = ss(overlap.min = 0.9),
             cc = ss(type1 = "cc", type2 = "cc"), sdy = ss(sdY1 = 1, sdY2 = 1.3), shuffled = ss(shuffle = TRUE), seed7 = ss(seed = 7), other_n = ss(N1 = 5000, N2 = 800))
  susie_case("susie_shared", susie_traits(120, 400, 801, 40, 40), sp)
  susie_case("susie_distinct", susie_traits(120, 400, 802, 30, 90), sp)
  susie_case("susie_two_signals", susie_traits(150, 400, 803, c(30, 100), c(100, 140)), sp[c("default", "notrim", "priors")])
  susie_case("susie_three_one", susie_traits(150, 400, 804, c(20, 70, 120), 70, effect = 0.45), sp[c("default", "notrim", "shuffled")])
  # maxit and repeat_until_convergence of runsusie: a first fit too short to converge
  susie_case("susie_maxit", susie_traits(150, 400, 803, c(30, 100), c(100, 140)), list(maxit2 = ss(maxit = 2), maxit2_norepeat = ss(maxit = 2, norepeat = TRUE), maxit50_norepeat = ss(maxit = 50, norepeat = TRUE)))
  susie_case("susie_null_one", susie_traits(100, 400, 805, 50, integer(0)), sp[c("default", "notrim")])
  susie_case("susie_null_both", susie_traits(100, 400, 806, integer(0), integer(0)), sp[c("default")])
  susie_case("susie_strong", susie_traits(120, 400, 807, c(25, 60), c(60, 95), effect = 1.2), sp[c("default", "notrim", "priors", "cc")])
  susie_case("susie_wide_sets", susie_traits(400, 300, 808, 200, 200, effect = 0.22), sp[c("default", "seed7")])
  # long blocks of near-perfect LD: credible sets of more than 100 variants, whose purity susieR computes on a random sample
  susie_case("susie_wide_ld", susie_traits(320, 300, 809, 160, 160, effect = 0.5, ld = 0.997), sp[c("default", "seed7", "notrim")])
  susie_case("susie_wide_ld_two", susie_traits(320, 300, 810, 60, 250, effect = 0.5, ld = 0.997), sp[c("default", "seed7")])
}

# ---- the order R gives to names (ICU collation, which decides the order of merge()) ------------------------
if ("collate" %in% parts) {
  dir <- file.path(root, "collate"); unlink(dir, recursive = TRUE); dir.create(dir)
  ch <- rawToChar(as.raw(32:126), multiple = TRUE)
  set.seed(1); pool <- c(ch, rep(c(letters, LETTERS, 0:9), 3), rep(c("_", ":", "-", ".", " "), 4))
  x <- unique(c(ch, vapply(seq_len(6000), function(i) paste(sample(pool, sample(1:9, 1), TRUE), collapse = ""), ""),
                snp_names(300, "mixed", 3)$snp, snp_names(300, "chrpos", 4)$snp, paste0("rs", sample.int(1e5, 300))))
  x <- x[!grepl("^ | $|\t", x) | nchar(x) == 1]            # a table cell cannot begin or end with a blank
  writeLines(x, file.path(dir, "names.txt"))
  writeLines(x[order(x)], file.path(dir, "sorted.txt"))
  # keys of two columns joined by a carriage return, as merge() sorts them
  p <- sample(c(1e5, 123456, 99999, 1e6, 2e5, 1000000 + 1:20), length(x), TRUE)
  k <- paste(x, p, sep = "\r"); o <- order(k)
  writeLines(paste(x, format(p, scientific = FALSE, trim = TRUE), sep = "\t"), file.path(dir, "pairs.txt"))
  writeLines(as.character(o), file.path(dir, "pairs_order.txt"))
  writeLines(paste(as.character(c(1e5, 123456, 99999, 1e6, 2e5, 1e15, 1e-5, 100000L, 0.1 + 0.2, 1/3, 1e5 + 0.5, 123456789012, 1e22, 5e-324)), collapse = "\t"), file.path(dir, "as_character.txt"))
}
cat("answer key written to", root, "\n")
