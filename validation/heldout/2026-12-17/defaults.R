# A second calculation to isolate the default-mode changes. Never used for
# generating the frozen reference. Replace only the documented operations.
nearest <- function(path, header=TRUE) {
    path <- sub('work/inputs/', 'work/nearest/',path)
    d <- data.table::fread(path,header=header,colClasses="character")
    for (k in setdiff(names(d),"snp")) {
        # Exact binary64 inputs from Python's float.hex
        if (k %in% c("effect_allele","other_allele","ref","alt","molecular_trait_id","rsid")) next
        d[[k]] <- as.numeric(d[[k]])
    }
    d
}
original <- coloc::coloc.abf
environment(original) <- list2env(list(merge=function(x,y) {
    z <- base::merge(x,y)
    z[order(match(z$snp,x$snp)),,drop=FALSE]
}),parent=environment(original))
grid <- coloc::sensitivity
expr <- deparse(body(grid),width.cutoff=500L)
j <- grep("testp12 <-",expr)
stopifnot(length(j)==1)
expr[j] <- sub("min(p1, p1)", "min(p1, p2)",expr[j],fixed=TRUE)
expr[j] <- paste0(expr[j],"\n testp12[c(1,npoints)] <- c(p1*p2,min(p1,p2))")
body(grid) <- parse(text=expr)[[1]]

