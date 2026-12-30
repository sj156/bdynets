#!/usr/bin/env Rscript
# On one Mac, execute the two workload partitions serially and report in place.
# Each fit can then use all ten cores without racing the other model.
root <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])))
args <- commandArgs(TRUE)
if(any(!grepl("^--(profile|action|output|cores)=.+$",args)) || anyDuplicated(sub("=.*","",args)))
  stop("Choose --profile=smoke|pilot|full --action=plan|check|run|report [--cores=N] [--output=PATH]")
arg <- function(key,default) {
  x <- args[startsWith(args,paste0("--",key,"="))]
  if(length(x))sub("^[^=]+=","",x) else default
}
profile <- arg("profile","full")
action <- arg("action","plan")
out <- path.expand(arg("output","~/bdynets-chicago/one-mac"))
stopifnot(profile %in% c("smoke","pilot","full"),action %in% c("plan","check","run","report"))
limit <- if(profile=="full")10L else 4L
cores <- as.numeric(arg("cores",as.character(limit)))
if(!is.finite(cores)||cores!=as.integer(cores)||cores<1L||cores>limit)stop("Invalid number of cores.")
if(action!="report" && profile=="full" && cores!=10L)stop("Full fits need ten workers.")
cores <- as.integer(cores)
rscript <- file.path(R.home("bin"),"Rscript")
Sys.setenv(OMP_NUM_THREADS=1,VECLIB_MAXIMUM_THREADS=1,OPENBLAS_NUM_THREADS=1,
           MKL_NUM_THREADS=1,NUMEXPR_NUM_THREADS=1,BLIS_NUM_THREADS=1,BDYNETS_NEURAL_THREADS=1)
call_script <- function(file,...) {
  cmd <- c("--vanilla",file.path(root,file),paste0("--profile=",profile),...)
  rc <- system2(rscript,shQuote(cmd))
  if(rc!=0L)stop(file," exited with status ",rc,". Earlier results and checkpoints remain in ",out,
      call.=FALSE)
}
if(action %in% c("check","run")) {
  source(file.path(root,"setup.R"))
  .study_dependencies(read.dcf(file.path(root,"bdynets","DESCRIPTION")))
  py <- Sys.which(path.expand(Sys.getenv("BDYNETS_PYTHON","python3")))
  if(!nzchar(py) || system2(py,c("-B","-c",shQuote("import torch, numpy; print('PyTorch', torch.__version__, 'NumPy', numpy.__version__)")))!=0L)
    stop("Set BDYNETS_PYTHON to your Python with NumPy and PyTorch. See README.md.",call.=FALSE)
  cat("Physical cores detected by R",parallel::detectCores(logical=FALSE),
      " Requested concurrent chains",cores,"\n")
}
if(action!="report"){
  job <- if(action=="run")"run" else "plan"
  for(part in c("mac-mini.R","linux.R"))
    call_script(part,paste0("--action=",job),paste0("--cores=",cores),paste0("--output=",out))
}
if(action %in% c("run","report")){
  dest <- tempfile(paste0("report-",profile,"-"),tmpdir=out)
  call_script("report.R",paste0("--cores=",cores),paste0("--mac=",out),paste0("--linux=",out),paste0("--output=",dest))
  cat("Combined report",file.path(dest,switch(profile,full="large",pilot="reference",smoke="smoke"),"index.html"),"\n")
}
