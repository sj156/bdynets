#!/usr/bin/env Rscript
# Reproducible 24-route study. Default action is a read-only plan.
entry <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
entry <- normalizePath(gsub("~+~"," ",entry,fixed=TRUE),mustWork=TRUE)
paper <- dirname(dirname(entry))
repo <- dirname(paper)
study <- file.path(paper,"applications","divvy","study")
datadir <- file.path(dirname(study),"workstation")
args <- commandArgs(TRUE)
if(any(!grepl("^--[a-z-]+=.+",args))) stop("Use --key=value arguments.")
opts <- as.list(sub("^--[a-z-]+=","",args))
names(opts) <- sub("^--([^=]+)=.*","\\1",args)
stopifnot(!anyDuplicated(names(opts)),all(names(opts) %in% c("action","profile","jobs",
 "cores","results-dir","from","library","archive","install-deps")))
opt <- function(k,default) if(is.null(opts[[k]])) default else opts[[k]]
action <- opt("action","plan")
profile <- opt("profile","publication")
stopifnot(action %in% c("setup","plan","check","audit","replay","run","report","export"),
          grepl("^[1-9][0-9]*$",opt("cores","10")))
cores <- as.integer(opt("cores","10"))
stopifnot(is.finite(cores))
absolute <- function(x) {
  p <- path.expand(x)
  if(grepl("^(/|[A-Za-z]:[/\\\\])",p)) p else file.path(getwd(),p)
}
base <- absolute(opt("results-dir",file.path("results","divvy-study")))
root <- file.path(base,profile)
parents <- file.path(vapply(strsplit(opt("from",base),",",fixed=TRUE)[[1]],absolute,""),profile)
# Keep earlier result-local libraries usable. New runs share the paper setup.
old_lib <- file.path(base,"library")
lib <- if (!is.null(opts$library)) absolute(opts$library) else
  if (file.exists(file.path(old_lib,"divvy-source.rds"))) old_lib else NULL
original <- if(!is.null(opts$archive)) absolute(opts$archive) else NULL
setwd(study)
source("../gls/design.R")
source(file.path(paper,"applications/results.R"))
source("../gls/io.R")
jobs <- divvy_plan(profile)
selection <- opt("jobs","all")
ids <- switch(selection,all=jobs$job,annual=jobs$job[1:2],"3h"=jobs$job[3:4],"24h"=jobs$job[5:6],
  gls=jobs$job[c(1,3,5)],adaptive=jobs$job[c(2,4,6)],strsplit(selection,",",fixed=TRUE)[[1]])
stopifnot(length(ids)>0L,!anyDuplicated(ids),all(ids %in% jobs$job))
jobs <- jobs[match(ids,jobs$job),]
if(action=="plan") {
  print(jobs,row.names=FALSE)
  message(nrow(jobs)," parent fit(s). Count model ", Sys.getenv("GLS_COUNT_MODEL","kowal"),
          ", selection ", Sys.getenv("GLS_SELECTION","amplitude"))
  if(!is.null(opts[["results-dir"]])) {
    dir.create(base,showWarnings=FALSE,recursive=TRUE)
    write.csv(jobs,file.path(base,paste0("plan-",profile,".csv")),row.names=FALSE)
  }
  quit(save="no")
}
source(file.path(paper,"R","package-library.R"))
if(action=="audit") {
  gls_activate_library(lib)
  divvy_audit(file.path(base,"history"))
  quit(save="no")
}
source(file.path(paper,"setup_environment.R"))
setup_gls_environment(repo, lib=lib, check=action!="setup", divvy=TRUE,
                      install_deps=opt("install-deps","no")=="yes")
if(action=="setup") {
  if(!rmarkdown::pandoc_available()) message("Install Pandoc before rendering a report.")
  quit(save="no")
}
source("../gls/analysis.R")
source("../gls/annual.R")
source("../gls/projection.R")
verify_inputs()
if(action=="replay") {
  if(is.null(original)) stop("Pass --archive=/path/to/annual-gls")
  replay <- new.env(parent=globalenv())
  replay$commandArgs <- function(...) c(original,file.path(base,"historical-replay"))
  sys.source("replay.R",envir=replay)
  quit(save="no")
}
panel <- divvy_panel(datadir)
if(action=="export") {
  # Include portable results only. Long-run checkpoints remain on their original machine.
  paths <- character()
  for(i in seq_len(nrow(jobs))) {
    job <- jobs[i,]
    part <- file.path(study_job_path(profile,job),"compact")
    check_result(file.path(base,part),case_key(job,datadir),job)
    paths <- c(paths,file.path(part,c("complete.rds","result.rds")))
  }
  dest <- file.path(base,paste0("divvy-",profile,"-",paste(jobs$job,collapse="_"),".tar.gz"))
  setwd(base)
  bdynets::bdynets_atomic_write(dest,function(tmp) {
    utils::tar(tmp,paths,compression="gzip",tar="internal")
    stopifnot(setequal(utils::untar(tmp,list=TRUE,tar="internal"),paths))
  })
  message("Verified return archive: ",dest)
} else if(action=="run") {
  if(is.null(opts$jobs)) stop("Specify --jobs=annual, 3h, 24h, gls, adaptive, all or individual job IDs.")
  for(i in seq_len(nrow(jobs))) divvy_run(panel,jobs[i,],root,datadir,cores)
} else if(action=="report") {
  source("../gls/report.R")
  divvy_report(panel,jobs,root,datadir,parents)
} else {
  source("checks.R")
}
