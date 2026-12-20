#!/usr/bin/env Rscript
# Study 4. Common and partial reversals on matched panels.
entry <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
paper <- dirname(dirname(normalizePath(gsub("~+~"," ",entry,fixed=TRUE))))
library_dir <- file.path(dirname(paper),"R-library")
if (dir.exists(library_dir)) .libPaths(c(library_dir,.libPaths()))
here <- file.path(paper,"experiments","04-sign-reversal")
for (name in c("driver-options.R","driver-io.R")) source(file.path(here,name))
for (name in c("design","inventory","finish","analysis","diagnostics","report"))
  source(file.path(here,"publication",paste0(name,".R")))

main <- function(args) {
  opt <- list(action="plan",`results-dir`="~/bdynets-results",cores="12",reserve="40",
              grid="paired",profile="full")
  keys <- sub("^--([^=]+)=.*$","\\1",args)
  if (any(!grepl("^--[a-z-]+=.+$",args)) || anyDuplicated(keys) || !all(keys %in% names(opt)))
    stop("Use --action=data|plan|run|report --results-dir=PATH --cores=12 [--grid=paired|full] [--reserve=40] [--profile=smoke].")
  opt[keys] <- as.list(sub("^--[^=]+=","",args))
  if (!opt$action %in% c("data","plan","run","report") || !opt$grid %in% c("paired","full") ||
      !opt$profile %in% c("full","smoke") || !all(grepl("^[1-9][0-9]{0,5}$",c(opt$cores,opt$reserve))))
    stop("Invalid action, grid, profile, core budget or disk reserve.")
  parent <- path.expand(opt[["results-dir"]])
  if (!grepl("^(/|[A-Za-z]:/)",parent)) stop("Choose an absolute --results-dir.")
  dir.create(parent,showWarnings=FALSE,recursive=TRUE)
  parent <- normalizePath(parent,mustWork=TRUE)
  rows <- s4p_roster(parent,opt$grid,opt$profile)
  root <- dirname(dirname(dirname(rows$dir[1L])))
  out <- file.path(root,"publication")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  Sys.unsetenv("BDYNETS_GRID_SCRIPTS")
  Sys.setenv(BDYNETS_FLAT_STUDY_ROOT=root,OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,
             MKL_NUM_THREADS=1,VECLIB_MAXIMUM_THREADS=1,BLIS_NUM_THREADS=1,GOTO_NUM_THREADS=1,
             R_LIBS=paste(.libPaths(),collapse=.Platform$path.sep))
  if (opt$action!="plan") {
    lock <- s4_lock(file.path(parent,"remote.lock"))
    on.exit(filelock::unlock(lock))
  } else if (s4p_busy(file.path(parent,"remote.lock"))) message("Another launcher is active. Live inventory only.")
  config <- list(here=here,model="adaptive",methods="adaptive-gls",profile=opt$profile)
  config$runtime <- s4_runtime(config)
  ctx <- list(out=out,rows=rows,config=config,streams=s4p_streams(),
              reference=file.path(here,"reference","pilot-001"),
              mixed_scorer=unname(s4_hash(file.path(here,"publication","score-mixed.R"))))
  if (opt$action %in% c("data","run")) {
    for (i in which(rows$required)) s4p_inputs(rows[i,],ctx,create=TRUE)
    message("Verified ",sum(rows$required)," requested panels.")
    if (opt$action=="data") return(invisible(NULL))
  }
  jobs <- s4p_scan(ctx,rows)
  s4p_inventory(ctx,jobs)
  if (opt$action=="plan") return(invisible(NULL))
  if (opt$action=="run") jobs <- s4p_finish(ctx,jobs,as.integer(opt$cores),as.integer(opt$reserve))
  s4p_report(ctx,jobs[jobs$required,])
}
main(commandArgs(TRUE))
