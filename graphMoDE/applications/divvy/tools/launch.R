# Resolve the application via the launcher path and explicit outputs via the caller's directory.
divvy_launch <- function(method, root, args) {
    joint <- method=="comparison"
    if (any(!grepl("^--[a-z-]+=.+", args))) stop("Use --key=value arguments.")
    opts <- as.list(sub("^--[a-z-]+=", "", args))
    names(opts) <- sub("^--([^=]+)=.*", "\\1", args)
    allowed <- c("action","profile","cores","output",if (!joint) "chunk")
    if (anyDuplicated(names(opts)) || !all(names(opts) %in% allowed))
        stop("Pass each option once. Available options are ",paste(allowed,collapse=", "),".")
    get_opt <- function(key, default) if (is.null(opts[[key]])) default else opts[[key]]
    action <- get_opt("action", "plan")
    profile <- get_opt("profile", "pilot")
    if (!profile %in% c("pilot","smoke")) stop("Specify --profile=pilot or --profile=smoke.")
    if (!action %in% c("plan","run","report")) stop("Use --action=plan, run or report.")
    if (action=="report" && (!joint || profile=="smoke"))
        stop("Use tools/divvy-compare.R --action=report after scoring the pilot.")
    cores <- get_opt("cores", if (.Platform$OS.type=="windows") "1" else if (joint) "8" else "4")
    chunk <- get_opt("chunk", if (profile=="pilot") "250" else "6")
    if (!all(grepl("^[1-9][0-9]*$", c(cores,chunk)))) stop("Cores and chunk size must be positive integers.")
    if (.Platform$OS.type=="windows" && cores!="1") stop("Use --cores=1 on Windows.")
    out <- path.expand(get_opt("output",file.path(root,if (profile=="pilot") "results" else "tests")))
    if (!grepl("^(/|[A-Za-z]:[/\\\\])",out)) out <- file.path(getwd(),out)
    old <- setwd(root)
    on.exit(setwd(old),add=TRUE)
    run <- function(file,argv=character()){
        status <- system2(file.path(R.home("bin"),"Rscript"),shQuote(c("--vanilla",file,argv)))
        if (status!=0L) stop(file, " failed with exit status ",status)
    }
    if (action!="report") run("input/verify.R")
    message(method," / ",profile," / ",action," / ",out)
    if (!joint) {
        run("run.R",c(paste0("--method=",method),paste0("--action=",action),
            paste0("--profile=",if(profile=="pilot") "pilot" else "test"),
            paste0("--cores=",cores),paste0("--chunk=",chunk),paste0("--output=",out)))
        return(invisible(NULL))
    }
    required <- file.path(out,paste0(rep(c("graphMoDE","MoDE"),each=4),"-",1:4,".rds"))
    if (action=="plan") {
        print(data.frame(chain=basename(required),present=file.exists(required)),row.names=FALSE)
        return(invisible(NULL))
    }
    if (!all(file.exists(required))) stop("Run both fit launchers first. Missing ",paste(basename(required[!file.exists(required)]),collapse=", "))
    Sys.setenv(DIVVY_OUTPUT=out,PILOT_CORES=cores)
    if (action=="report") {
        rmarkdown::render("Divvy.Rmd",output_dir=out,quiet=TRUE,envir=new.env(parent=globalenv()))
        message("Report written to ",file.path(out,"Divvy.html"))
    } else if (profile=="smoke") {
        run("tools/check-smoke.R")
    } else {
        for (file in c("summary-partitions.R","summary-diagnostics.R","score.R","sensitivity.R","verify-results.R"))
            run(file)
    }
}
