library(coloc)
library(data.table)
setDTthreads(1)
stopifnot(getRversion()=="4.3.3", packageVersion("coloc")=="5.2.3",
          packageVersion("susieR")=="0.14.2", grepl("libblas", extSoftVersion()[["BLAS"]]))
root <- commandArgs(TRUE)[1]
dir.create(root, showWarnings=FALSE)
emit <- function(df, dest) {
    df <- as.data.frame(df)
    for (j in seq_along(df)) if (is.numeric(df[[j]]))
        df[[j]] <- sprintf("%a", as.double(df[[j]]))
    write.table(df, dest, row.names=FALSE, quote=FALSE, sep="\t")
}
run <- function(line) {
    a <- strsplit(line,"\t",fixed=TRUE)[[1]]
    id <- a[1]
    method <- a[2]
    opt <- function(k, default=NULL) {
        j <- match(paste0("--",k),a)
        if (is.na(j)) default else a[j+1]
    }
    prefix <- file.path(root,id)
    mat <- function(k) as.matrix(fread(opt(k),header=TRUE))
    dataset <- function(i) {
        d <- as.list(fread(opt(paste0("d",i)), header=TRUE))
        d$type <- opt(paste0("type",i))
        for (k in c("N","s","sdY")) {
            val <- opt(paste0(tolower(k),i))
            if (!is.null(val)) d[[k]] <- as.numeric(val)
        }
        if (method=="susie") {
            d$LD <- mat(if(i=="2" && !is.null(opt("ld2"))) "ld2" else "ld")
            rownames(d$LD) <- colnames(d$LD)
        }
        d
    }
    p <- list()
    for (k in c("p1","p2","p12")) if (!is.null(opt(k))) p[[k]] <- as.numeric(opt(k))
    if (method=="batch") {
        g <- fread("work/inputs/batch0.tsv")
        q <- fread("work/inputs/batch1.tsv")
        snp <- paste(g$chromosome, g$base_pair_location, "A", "C", sep=":")
        d1 <- list(snp=snp, beta=g$beta, varbeta=g$standard_error^2,
                   MAF=pmin(g$effect_allele_frequency,1-g$effect_allele_frequency), N=1624, type="quant")
        d2 <- list(snp=snp, beta=q$beta, varbeta=q$se^2, MAF=q$maf, N=1624, type="quant")
        if (as.numeric(opt("min-common",50)) > nrow(g)) return(NULL)
        r <- do.call(coloc.abf,c(list(d1,d2),p))
        emit(data.frame(region_id="block1", tissue="sample", gene="geneX",
                        n1=128,n2=128,nsnps=128,H0=r$summary[2],H1=r$summary[3],
                        H2=r$summary[4],H3=r$summary[5],H4=r$summary[6],as.list(r$priors)),
             paste0(prefix,".batch.tsv"))
        emit(r$results,paste0(prefix,".variants.tsv"))
        return(NULL)
    }
    if (method=="sensitivity") {
        pair <- sub(".summary.tsv$","",opt("summary"))
        x <- sensitivity(previous[[pair]],rule=opt("rule"),doplot=FALSE)
        emit(x,paste0(prefix,".grid.tsv"))
        return(NULL)
    }
    if (method=="finemap") {
        emit(do.call(finemap.abf,c(list(dataset("")),p)),paste0(prefix,".fine.tsv"))
        return(NULL)
    }
    if (method=="susie") {
        set.seed(as.integer(opt("seed",1)))
        args <- list(maxit=as.integer(opt("max-iter",100)),
                     repeat_until_convergence=!("--no-repeat" %in% a))
        if (!is.null(opt("susie-args"))) args$L <- 3L
        r <- do.call(coloc.susie,c(list(dataset("1"),dataset("2"),susie.args=args),p))
    } else if (method=="abf") {
        r <- do.call(coloc.abf,c(list(dataset("1"),dataset("2")),p))
        if (startsWith(id,"pair") && as.integer(sub("pair","",id)) < 100)
            previous[[id]] <<- r
    } else if (method=="bf") {
        r <- do.call(coloc.bf_bf,c(list(mat("bf1"),mat("bf2")),p))
    } else r <- do.call(finemap.bf,c(list(mat("bf")),p))
    if (is.data.table(r)) r <- list(summary=r)
    s <- if (is.data.frame(r$summary)) r$summary else as.data.frame(as.list(r$summary))
    if (length(r$priors)) for (k in names(r$priors)) s[[k]] <- r$priors[[k]]
    emit(s,paste0(prefix,".summary.tsv"))
    if (!is.null(r$results)) emit(r$results,paste0(prefix,".results.tsv"))
}
previous <- list()
calls <- readLines("work/calls")
if (length(commandArgs(TRUE))>1)
    calls <- grep("^(pair0|grid0|fine1|susie1|twoBF1|batch0|missing)\t",calls,value=TRUE)
for (line in calls) {
    id <- sub("\t.*","",line)
    messages <- character()
    status <- tryCatch(withCallingHandlers({
        run(line)
        0L
    },warning=function(w) {
        messages <<- c(messages,paste0("Warning: ",conditionMessage(w)))
        invokeRestart("muffleWarning")
    }), error=function(e) {
        messages <<- c(messages,paste0("Error: ",conditionMessage(e)))
        1L
    })
    writeLines(c(as.character(status),messages),file.path(root,paste0(id,".status")))
}

