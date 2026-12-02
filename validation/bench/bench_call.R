# One call of coloc.abf() as the number of variants grows: the original inside an R session,
# the coloc_fast program on two files, and the program called from R (r/coloc_fast.R).
#   Rscript bench_call.R OUT.tsv COLOC_FAST_BINARY [sizes...]
# Synthetic data (two traits on n variants, one shared signal). For every size: CPU seconds
# (user plus system, of the R process and of the processes it starts) and wall seconds, the
# least of the repeats; and whether the three give the same five posterior probabilities.
suppressMessages({library(coloc); library(data.table)})
a <- commandArgs(TRUE); out <- a[1]; bin <- a[2]
sizes <- if (length(a) > 2) as.integer(a[-(1:2)]) else c(100L, 1000L, 10000L, 100000L, 1000000L)
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
options(coloc_fast.bin = bin); source(file.path(here, "..", "..", "r", "coloc_fast.R"))
make <- function(n, seed) { set.seed(seed)
  maf <- runif(n, 0.01, 0.5); pos <- sort(sample.int(5e7, n)); snp <- paste0("chr1:", pos, ":A:G"); k <- sample.int(n, 1)
  one <- function(N, z) { v <- 1 / (2 * N * maf * (1 - maf)); b <- rnorm(n, 0, sqrt(v)); b[k] <- b[k] + z * sqrt(v[k])
    list(snp = snp, position = pos, beta = b, varbeta = v, MAF = maf, N = N, type = "quant") }
  list(one(20000, 8), one(600, 6)) }
cpu <- function(expr) { t0 <- proc.time(); force(expr); t <- proc.time() - t0; c(cpu = sum(t[c(1, 2, 4, 5)], na.rm = TRUE), wall = t[[3]]) }
best <- function(f, reps) { m <- sapply(seq_len(reps), function(i) f()); c(cpu = min(m["cpu", ]), wall = min(m["wall", ])) }
rows <- list()
for (n in sizes) { d <- make(n, n); reps <- if (n >= 1e5) 3 else 7
  dir <- tempfile("bench_", tmpdir = "/dev/shm"); dir.create(dir)
  f1 <- file.path(dir, "d1.tsv"); f2 <- file.path(dir, "d2.tsv")
  for (j in 1:2) fwrite(as.data.table(d[[j]][c("snp", "position", "beta", "varbeta", "MAF")]), c(f1, f2)[j], sep = "\t")
  d1 <- fread(f1); d2 <- fread(f2)          # the numbers as they are in the files, for all three
  D1 <- c(as.list(d1), list(N = 20000, type = "quant")); D2 <- c(as.list(d2), list(N = 600, type = "quant"))
  r <- NULL; t_r <- best(function() cpu(suppressWarnings(capture.output(r <<- coloc.abf(D1, D2)))), reps)
  args <- c("abf", "--d1", f1, "--d2", f2, "--type1", "quant", "--type2", "quant", "--n1", "20000", "--n2", "600", "--exact", "--out", file.path(dir, "o"))
  t_f <- best(function() cpu(system2(bin, args, stdout = FALSE, stderr = FALSE)), reps)
  s <- fread(file.path(dir, "o.summary.tsv"))
  q <- NULL; t_q <- best(function() cpu(suppressWarnings(q <<- coloc_fast_abf(D1, D2, exact = TRUE))), reps)
  same <- function(x) all(sprintf("%a", as.numeric(x)) == sprintf("%a", as.numeric(r$summary[2:6])))
  rows[[length(rows) + 1]] <- data.table(variants = n, nsnps = r$summary[[1]], r_cpu_s = t_r[["cpu"]], r_wall_s = t_r[["wall"]], fast_cpu_s = t_f[["cpu"]], fast_wall_s = t_f[["wall"]],
    from_r_cpu_s = t_q[["cpu"]], from_r_wall_s = t_q[["wall"]], program_same = same(unlist(s[1, 2:6])), from_r_same = same(q$summary[2:6]))
  unlink(dir, recursive = TRUE); fwrite(rbindlist(rows), out, sep = "\t"); cat(n, "done\n")
}
