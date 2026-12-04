# Charts of the benchmarks, as hand-written SVG in a light and a dark version (docs/img/).
# Usage: Rscript plot_bench.R <directory with runs.tsv and call.tsv> <output directory>
# Times are CPU seconds (user plus system). runs.tsv is written by summarise_bench.R.
a <- commandArgs(trailingOnly = TRUE)
res <- a[1]; out <- a[2]
theme <- list(light = list(bg = "#ffffff", text = "#1f2328", sub = "#59636e", grid = "#e7e7e4", stock = "#898781", fast = "#2a78d6", fast4 = "#7fb2ee"),
              dark  = list(bg = "#0d1117", text = "#f0f6fc", sub = "#9198a1", grid = "#30363d", stock = "#898781", fast = "#3987e5", fast4 = "#1f4f8f"))
fmt <- function(v) formatC(v, format = "fg", digits = 3, big.mark = ",", flag = "")

# Line chart with both axes on a log scale. series: list of list(name, colour key, x, y).
line_chart <- function(name, title, subtitle, series, xlab, unit, alt) {
    series <- lapply(series, function(s) { o <- order(s$x); k <- is.finite(s$y[o]) & s$y[o] > 0; s$x <- s$x[o][k]; s$y <- s$y[o][k]; s })
    series <- series[vapply(series, function(s) length(s$x) > 0, TRUE)]
    xs <- unlist(lapply(series, `[[`, "x")); ys <- unlist(lapply(series, `[[`, "y"))
    W <- 760; H <- 380; x0 <- 62; x1 <- 740; y0 <- 324; y1 <- 84
    lx <- range(log10(xs)); ly <- c(floor(min(log10(ys))), ceiling(max(log10(ys))))
    if (diff(lx) == 0) lx <- lx + c(-0.5, 0.5)
    px <- function(x) x0 + (log10(x) - lx[1]) / diff(lx) * (x1 - x0)
    py <- function(y) y0 - (log10(y) - ly[1]) / diff(ly) * (y0 - y1)
    for (mode in names(theme)) {
        t <- theme[[mode]]
        s <- sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" role="img" aria-label="%s" font-family="-apple-system,BlinkMacSystemFont,\'Segoe UI\',\'Noto Sans\',Helvetica,Arial,sans-serif">', W, H, W, H, alt)
        s <- c(s, sprintf('<rect width="%d" height="%d" fill="%s"/>', W, H, t$bg),
               sprintf('<text x="0" y="22" font-size="17" font-weight="600" fill="%s">%s</text>', t$text, title),
               sprintf('<text x="0" y="44" font-size="13" fill="%s">%s</text>', t$sub, subtitle))
        lxpos <- 0
        for (q in series) {
            s <- c(s, sprintf('<rect x="%.0f" y="58" width="12" height="12" rx="2" fill="%s"/><text x="%.0f" y="69" font-size="13" fill="%s">%s</text>', lxpos, t[[q$col]], lxpos + 18, t$text, q$name))
            lxpos <- lxpos + 34 + 7.2 * nchar(q$name)
        }
        for (e in seq(ly[1], ly[2])) {
            y <- py(10^e)
            s <- c(s, sprintf('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="1"/><text x="%d" y="%.1f" font-size="12" fill="%s" text-anchor="end">%s %s</text>', x0, y, x1 + 10, y, t$grid, x0 - 8, y + 4, t$sub, fmt(10^e), unit))
        }
        for (x in sort(unique(series[[1]]$x))) s <- c(s, sprintf('<text x="%.1f" y="%d" font-size="12" fill="%s" text-anchor="middle">%s</text>', px(x), y0 + 20, t$sub, fmt(x)))
        s <- c(s, sprintf('<text x="%d" y="%d" font-size="12" fill="%s" text-anchor="middle">%s</text>', (x0 + x1) %/% 2, y0 + 42, t$sub, xlab))
        for (q in series) {
            s <- c(s, sprintf('<polyline fill="none" stroke="%s" stroke-width="2" points="%s"/>', t[[q$col]], paste(sprintf("%.1f,%.1f", px(q$x), py(q$y)), collapse = " ")),
                   sprintf('<circle cx="%.1f" cy="%.1f" r="3.5" fill="%s"/>', px(q$x), py(q$y), t[[q$col]]))
        }
        # the last value of each line, written above its point; labels that would collide are moved apart
        ex <- vapply(series, function(q) px(q$x[length(q$x)]), 0); ev <- vapply(series, function(q) q$y[length(q$y)], 0)
        ey <- py(ev) - 9; o <- order(ey)
        if (length(ev) > 2) ey[which.min(ev)] <- py(min(ev)) + 18      # the lowest of three lines is labelled below its point
        for (i in seq_along(o)[-1]) if (ey[o[i]] - ey[o[i - 1]] < 14 && abs(ex[o[i]] - ex[o[i - 1]]) < 60) ey[o[i]] <- py(ev[o[i]]) + 18
        s <- c(s, sprintf('<text x="%.1f" y="%.1f" font-size="12" fill="%s" text-anchor="end">%s %s</text>', ex, ey, t$text, fmt(ev), unit))
        writeLines(paste(c(s, "</svg>"), collapse = ""), file.path(out, sprintf("%s-%s.svg", name, mode)))
    }
}
bar_chart <- function(name, rows, alt) {
    W <- 760; H <- 80 * length(rows); x0 <- 0; x1 <- 470
    for (mode in names(theme)) {
        t <- theme[[mode]]
        s <- c(sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" role="img" aria-label="%s" font-family="-apple-system,BlinkMacSystemFont,\'Segoe UI\',\'Noto Sans\',Helvetica,Arial,sans-serif">', W, H, W, H, alt),
               sprintf('<rect width="%d" height="%d" fill="%s"/>', W, H, t$bg))
        for (i in seq_along(rows)) { r <- rows[[i]]; y <- 8 + (i - 1) * 80; w <- max(3, (x1 - x0) * r$fast / r$stock)
            s <- c(s, sprintf('<text x="0" y="%d" font-size="14" font-weight="600" fill="%s">%s</text><text x="%d" y="%d" font-size="12" fill="%s" text-anchor="end">%s</text>', y + 12, t$text, r$name, W, y + 12, t$sub, r$what),
                   sprintf('<rect x="%d" y="%d" width="%d" height="18" rx="3" fill="%s"/><text x="%d" y="%d" font-size="12" fill="%s">%s %s</text>', x0, y + 20, x1 - x0, t$stock, x1 + 8, y + 33, t$sub, r$stock_label, fmt_big(r$stock, r$unit)),
                   sprintf('<rect x="%d" y="%d" width="%.1f" height="18" rx="3" fill="%s"/><text x="%.1f" y="%d" font-size="12" fill="%s">coloc_fast %s</text><text x="%d" y="%d" font-size="14" font-weight="600" fill="%s" text-anchor="end">%s× less</text>',
                           x0, y + 42, w, t$fast, x0 + w + 8, y + 55, t$text, fmt_big(r$fast, r$unit), W, y + 55, t$fast, formatC(r$stock / r$fast, format = "fg", digits = 2))) }
        writeLines(paste(c(s, "</svg>"), collapse = ""), file.path(out, sprintf("%s-%s.svg", name, mode)))
    }
}
fmt_big <- function(v, unit) if (v >= 7200) sprintf("%.1f h", v / 3600) else if (v >= 120) sprintf("%.0f min", v / 60) else sprintf("%.0f s", v)
runs <- read.delim(file.path(res, "runs.tsv"), stringsAsFactors = FALSE)
get <- function(set, program) { k <- runs[runs$set == set & runs$program == program, ]; k[1, ] }
# 1: the two totals
rows <- lapply(list(c("campaign", "Public campaign: 800 GWAS loci, three tissues"), c("mhc", "The MHC: 24 windows of 500 kb, three tissues")), function(s) {
    st <- get(s[1], "original"); fa <- get(s[1], "coloc_fast --exact")
    list(name = s[2], what = sprintf("%s pairs, from the tables to the posteriors, CPU time", formatC(st$pairs, big.mark = ",", format = "d")), stock = st$cpu_s, fast = fa$cpu_s, stock_label = "tabix + fread + coloc.abf in R", unit = "s") })
bar_chart("speedup", rows, sprintf("CPU time of a pipeline in R with coloc 5.2.3 against coloc_fast: %s", paste(vapply(rows, function(r) sprintf("%s: %.0f s against %.0f s", r$name, r$stock, r$fast), ""), collapse = "; ")))
cat(vapply(rows, function(r) sprintf("speedup chart: %s: %.0f / %.1f s = %.1f times\n", r$name, r$stock, r$fast, r$stock / r$fast), ""))
# 2: the number of loci
sets <- c(n1 = 1, n10 = 10, n100 = 100, campaign = 800)
pick <- function(program, col) list(x = unname(sets), y = vapply(names(sets), function(s) get(s, program)[[col]], 0))
line_chart("bench_loci_time", "CPU time of a run as the number of loci grows", "CPU seconds, one thread; every gene of three GTEx tissues against each GWAS locus",
           list(c(list(name = "R pipeline with coloc 5.2.3", col = "stock"), pick("original", "cpu_s")), c(list(name = "coloc_fast", col = "fast"), pick("coloc_fast --exact", "cpu_s"))),
           "GWAS loci", "s", "CPU time by number of GWAS loci, the R pipeline against coloc_fast")
line_chart("bench_loci_memory", "Peak memory of a run as the number of loci grows", "GB",
           list(c(list(name = "R pipeline with coloc 5.2.3", col = "stock"), { p <- pick("original", "peak_mb"); p$y <- p$y / 1024; p }), c(list(name = "coloc_fast", col = "fast"), { p <- pick("coloc_fast --exact", "peak_mb"); p$y <- p$y / 1024; p })),
           "GWAS loci", "GB", "Peak memory by number of GWAS loci, the R pipeline against coloc_fast")
# 3: one call
cl <- read.delim(file.path(res, "call.tsv"))
line_chart("bench_call_time", "CPU time of one call as the number of variants grows", "CPU seconds; coloc.abf() inside R, the coloc_fast program on two files, and the program called from R",
           list(list(name = "coloc.abf() in R", col = "stock", x = cl$variants, y = cl$r_cpu_s), list(name = "coloc_fast abf", col = "fast", x = cl$variants, y = cl$fast_cpu_s), list(name = "coloc_fast from R", col = "fast4", x = cl$variants, y = cl$from_r_cpu_s)),
           "variants", "s", "CPU time of one colocalisation by number of variants: coloc in R, coloc_fast, and coloc_fast called from R")
