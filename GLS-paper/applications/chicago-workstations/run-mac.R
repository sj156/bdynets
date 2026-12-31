#!/usr/bin/env Rscript
# One Mac, one output root. No fits until an explicit run action.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
root <- dirname(normalizePath(script, mustWork=TRUE))
source(file.path(root,"launch.R"))
study_threads()
args <- commandArgs(TRUE)
if(any(!grepl("^--(profile|action|output|cores|competitor-cores)=.+$",args)) || anyDuplicated(sub("=.*","",args)))
  stop("Choose --profile=smoke|full --action=plan|check|run|report [--cores=N] [--competitor-cores=0|2] [--output=PATH]")
arg <- function(key,default) {
  x <- args[startsWith(args,paste0("--",key,"="))]
  if(length(x))sub("^[^=]+=","",x) else default
}
profile <- arg("profile","full")
action <- arg("action","plan")
out <- path.expand(arg("output","~/bdynets-chicago-9023/one-mac-8chains"))
stopifnot(profile %in% c("smoke","full"),action %in% c("plan","check","run","report"))
limit <- study_budget(profile)$chains
cores <- as.numeric(arg("cores",as.character(limit)))
if(!is.finite(cores)||cores<1L||cores>limit||cores!=as.integer(cores))stop("Invalid number of cores.")
if(action!="report" && profile=="full" && cores!=limit)stop("Full fits need ",limit," workers.")
cores <- as.integer(cores)
extra <- arg("competitor-cores","0")
if(!extra%in%c("0","2"))stop("Use --competitor-cores=0 for serial batches or 2 for two concurrent competitors.")
extra <- as.integer(extra)
rscript <- file.path(R.home("bin"),"Rscript")
driver <- function(file,...) c("--vanilla",file.path(root,file),paste0("--profile=",profile),...)

# Method selection leaves the original seeds, signatures and per-job locks intact.
make_queues <- function() {
  batch <- function(host,workers,methods="default") {
    rows <- study_plan(root,profile,methods=methods,host=host)
    list(host=host,workers=workers,methods=unique(rows$method),jobs=rows$job)
  }
  both <- list(batch("mac-mini",cores),batch("linux",cores))
  if(!extra)return(list(serial=both))
  queues <- list(
    GLS=list(batch("mac-mini",cores,"gls"),batch("linux",cores,"re")),
    counts=list(batch("mac-mini",1L,c(study_refs,study_counts)),batch("linux",1L,c("mlp","stgcn"))),
    graph=list(batch("linux",1L,"gwn")))
  jobs <- function(q)unlist(lapply(q,`[[`,"jobs"),use.names=FALSE)
  scheduled <- unlist(lapply(queues,jobs),use.names=FALSE)
  stopifnot(!anyDuplicated(scheduled),setequal(scheduled,jobs(both)))
  queues
}

run_queues <- function(queues) {
  logs <- tempfile(paste0("logs-",profile,"-",format(Sys.time(),"%Y%m%d-%H%M%S-")),tmpdir=out)
  stopifnot(dir.create(logs))
  cat("Logs in",logs,"\n")
  active <- list()
  on.exit(for(p in active)if(p$is_alive())p$kill_tree())
  failed <- character()
  repeat {
    for(name in names(queues)) {
      p <- active[[name]]
      if(!is.null(p)) {
        if(p$is_alive())next
        if(p$get_exit_status()!=0L) {
          message(name," had a failed batch. See ",logs)
          failed <- c(failed,name)
        }
        active[[name]] <- NULL
      }
      if(!length(queues[[name]]))next
      b <- queues[[name]][[1L]]
      queues[[name]] <- queues[[name]][-1L]
      log <- file.path(logs,paste0(name,"-",b$host,".log"))
      cmd <- driver(paste0(b$host,".R"),"--action=run",paste0("--cores=",b$workers),
                    paste0("--output=",out),paste0("--methods=",paste(b$methods,collapse=",")))
      active[[name]] <- processx::process$new(rscript,cmd,stdout=log,stderr="2>&1",cleanup_tree=TRUE)
      cat(format(Sys.time()),"Started",basename(log),"PID",active[[name]]$get_pid(),"\n")
    }
    if(!length(active))break
    Sys.sleep(1)
  }
  unique(failed)
}

if(action!="report") {
  queues <- make_queues()
  cat("Chicago 2017",profile,"in",out,"\n")
  for(name in names(queues))for(b in queues[[name]])
    cat(name,"| workers",b$workers,"| jobs",length(b$jobs),"|",paste(b$methods,collapse=", "),"\n")
  cat("Chains per Bayesian model",limit,"\n")
  cat("Inputs and job assignments verified. Maximum concurrent workers",cores+extra,"\n")
}
if(action %in% c("check","run")) {
  limits <- suppressWarnings(as.integer(Sys.getenv(c("SLURM_CPUS_PER_TASK","SLURM_CPUS_ON_NODE","MC_CORES","NSLOTS",
                                                      "PBS_NP","LSB_DJOB_NUMPROC"))))
  if(any(limits>0L & limits<cores+extra,na.rm=TRUE))
    stop("Scheduler allocation is below the combined chain and competitor worker count.")
  source(file.path(root,"setup.R"))
  .study_dependencies(read.dcf(file.path(root,"bdynets","DESCRIPTION")))
  if(extra && !requireNamespace("processx",quietly=TRUE))stop("Install processx for concurrent competitors.")
  py <- Sys.which(path.expand(Sys.getenv("BDYNETS_PYTHON","python3")))
  if(!nzchar(py) || system2(py,c("-B","-c",shQuote("import torch, numpy; print('PyTorch', torch.__version__, 'NumPy', numpy.__version__)")))!=0L)
    stop("Set BDYNETS_PYTHON to your Python with NumPy and PyTorch. See README.md.",call.=FALSE)
  physical <- parallel::detectCores(logical=FALSE)
  cat("Physical cores detected by R",physical,"\n")
  if(!is.na(physical) && physical<cores+extra)stop("Insufficient physical cores for this schedule.")
}
if(action%in%c("plan","check")) {
  cat("No fits started.\n")
  quit(save="no")
}

failed <- character()
if(action=="run") {
  if(!dir.exists(out))stopifnot(dir.create(out,recursive=TRUE))
  # Preserve the original lock for callers who explicitly reuse an older output root.
  lock <- filelock::lock(file.path(out,"run-10-2.lock"),timeout=0)
  if(is.null(lock))stop("Another one-Mac run is active in ",out)
  if(extra) {
    failed <- run_queues(queues)
  } else {
    for(b in queues$serial) {
      cmd <- driver(paste0(b$host,".R"),"--action=run",paste0("--cores=",cores),paste0("--output=",out))
      if(system2(rscript,shQuote(cmd))!=0L)failed <- c(failed,b$host)
    }
  }
}
# Always score verified jobs. Missing or failed fits remain visible in the
# report, which returns a nonzero status for an incomplete comparison.
dest <- tempfile(paste0("report-",profile,"-"),tmpdir=out)
cmd <- driver("report.R",paste0("--cores=",cores),paste0("--mac=",out),paste0("--linux=",out),paste0("--output=",dest))
status <- system2(rscript,shQuote(cmd))
html <- file.path(dest,study_panels(profile),"index.html")
if(file.exists(html))cat("Combined report",html,"\n")
if(status!=0L || length(failed))stop("Incomplete run. Check batch logs and ",file.path(dirname(html),"jobs.csv"),call.=FALSE)
