# Run from the project root in container/original:
# Rscript validation/golden/make_diagnostics.R
library(coloc)
library(data.table)
stopifnot(packageVersion("coloc") == "5.2.3", getRversion() == "4.3.3")

# Record the ordered diagnostic stream, escaping newlines for a single TSV row.
record <- function(method, input, expr) {
    messages <- character()
    status <- tryCatch(withCallingHandlers({
        expr
        0L
    }, warning = function(w) {
        messages <<- c(messages, paste0("Warning: ", conditionMessage(w)))
        invokeRestart("muffleWarning")
    }), error = function(e) {
        messages <<- c(messages, paste0("Error: ", conditionMessage(e)))
        1L
    })
    paste(method, input, status,
          if (length(messages)) gsub("\n", "\\n", paste(messages, collapse = "\n"), fixed = TRUE) else "-",
          sep = "\t")
}

rows <- character()
for (p in c("1e-420", "1e-351", "1e-350", "1.0e-350", "1e-320", "0", "2", "2.1")) {
    d <- as.list(fread(text = paste0("snp\tpvalues\tMAF\na\t", p, "\t0.2\nb\t0.5\t0.4\n")))
    rows <- c(rows, record("finemap", p, finemap.abf(c(d, list(type = "cc", N = 1624, s = 0.2)))))
}

# Both original and proposed priors invalid, then only the proposed grid invalid.
for (p12 in c("5.7e-5", "1e-5")) {
    obj <- list(summary = c(nsnps = 11, PP.H0.abf = 0.5, PP.H1.abf = 0.125, PP.H2.abf = 0.125,
                            PP.H3.abf = 0.125, PP.H4.abf = 0.125),
                priors = c(p1 = 1e-4, p2 = 2e-5, p12 = as.numeric(p12)))
    rows <- c(rows, record("sensitivity", p12, sensitivity(obj, rule = "H4 > 0.5", doplot = FALSE)))
}
writeLines(rows, "tests/diagnostics.tsv")
