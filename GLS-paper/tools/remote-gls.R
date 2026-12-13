#!/usr/bin/env Rscript
# Export the frozen comparison archive once. Run the resulting bundle on Linux.
file <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
paper <- dirname(dirname(normalizePath(gsub("~+~"," ",file,fixed=TRUE))))
args <- commandArgs(TRUE)
keys <- sub("^--([^=]+)=.*$","\\1",args)
opt <- list(action="plan",study="all",cores="56",bundle="",archive="")
if (any(!grepl("^--[a-z-]+=.+$",args)) || anyDuplicated(keys) || any(!keys %in% names(opt)))
  stop("Use --bundle=PATH --action=export|plan|run|report [--archive=SOURCE] [--study=all|2|3|4] [--cores=56].")
opt[keys] <- as.list(sub("^--[^=]+=","",args))
action <- match.arg(opt$action,c("plan","export","run","report"))
study <- match.arg(opt$study,c("all","2","3","4"))
if (!nzchar(opt$bundle) || !grepl("^[0-9]+$",opt$cores)) stop("Supply --bundle=PATH and a positive CPU budget.")
cores <- as.integer(opt$cores)
if (is.na(cores) || cores<4L) stop("Allow at least four cores.")
Sys.unsetenv(c("BDYNETS_FLAT_STUDY_ROOT","BDYNETS_STUDY3_QUEUE","BDYNETS_STUDY3_PILOT_SCHEDULE"))
Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",
           VECLIB_MAXIMUM_THREADS="1",BLIS_NUM_THREADS="1",GOTO_NUM_THREADS="1",
           R_LIBS=paste(.libPaths(),collapse=.Platform$path.sep))
for (pkg in c("bdynets","digest","filelock","processx","parallelly","posterior"))
  if (!requireNamespace(pkg,quietly=TRUE)) stop("Missing R package: ",pkg)
if (!exists(".gls_study_collapsed_step",asNamespace("bdynets"),inherits=FALSE))
  stop("Install bdynets from this checkout.")
for (name in c("cli","data","metrics","io","report","family","schedule"))
  source(file.path(paper,"experiments","study2",paste0(name,".R")))
source(file.path(paper,"R","grid-handoff.R"))

# Ship only the input data and compact scores. Preserve the exact RDS bytes for
# the published sign-reversal panels and the surge generator's input checks.
copy_inputs <- function(archive,root) {
  path3 <- "study3/panels/03-surges"
  path4 <- "study4-sign-reversal"
  panels <- read.csv(file.path(archive,path3,"panels.csv"))
  stopifnot(nrow(panels)==200L,!anyDuplicated(panels$path))
  r <- sprintf("rep-%03d",1:50)
  cases <- c("rho-015","rho-020","rho-025","rho-030")
  paths <- c("study3/study3-comparison.dcf",
             file.path(path3,c("config.rds","panels.csv",panels$path,
                               file.path(dirname(panels$path),"panel-info.rds"))),
             file.path(path4,"replicates",r,"panels.csv"),
             file.path(path4,"provenance","published-gls",c("forecasts.csv","structure.csv","panels.csv")),
             unlist(lapply(cases,function(id) file.path(path4,id,rep(r,each=3L),
                                                        c("data.rds","truth.rds","rng-stream.rds")))))
  for (rel in paths) {
    dest <- file.path(root,rel)
    dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
    if (!file.copy(file.path(archive,rel),dest)) stop("Cannot transfer input: ",rel)
  }
  if (!identical(unname(tools::md5sum(file.path(archive,paths))),
                 unname(tools::md5sum(file.path(root,paths))))) stop("Input transfer failed verification.")
}

export_bundle <- function() {
  if (!nzchar(opt$archive) || study!="all") stop("Export requires --archive=SOURCE and the full roster.")
  archive <- normalizePath(opt$archive,mustWork=TRUE)
  if (dir.exists(file.path(archive,"study3","adaptive","03-surges")) ||
      length(Sys.glob(file.path(archive,"study4-sign-reversal","rho-*","rep-*","adaptive-gls","job.rds"))))
    stop("This export expects unstarted full Studies 3 and 4. Resume the existing bundle if already transferred.")
  dest <- path.expand(opt$bundle)
  if (file.exists(dest)) stop("Choose a new export directory to preserve previous runs.")
  dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
  tmp <- tempfile("transfer-",tmpdir=dirname(dest))
  if (!dir.create(tmp)) stop("Could not stage export.")
  tmp <- normalizePath(tmp)
  on.exit(unlink(tmp,recursive=TRUE))
  copy_inputs(archive,tmp)
  grid_export(paper,archive,tmp)
  writeLines("adaptive-hierarchical-calendar-v3",file.path(tmp,"specification.txt"))
  inputs <- list.files(tmp,recursive=TRUE)
  hashes <- s2_hash(setNames(file.path(tmp,inputs),inputs))
  write.csv(data.frame(path=inputs,sha256=unname(hashes)),file.path(tmp,"inputs.csv"),row.names=FALSE)
  if (!file.rename(tmp,dest)) stop("Could not publish export.")
  message("Exported frozen comparison inputs to ",dest)
}

launch <- function(id,step) {
  entry <- file.path(paper,"tools",paste0("study",id,"-gls.R"))
  options <- c(paste0("--action=",step),paste0("--results-dir=",root),
               paste0("--cores=",cores),"--profile=full")
  # Registered archive defaults read published references during reporting.
  if (step!="report") options <- c(options,"--model=adaptive")
  status <- system2(file.path(R.home("bin"),"Rscript"),shQuote(c("--vanilla",entry,options)))
  if (status!=0L) stop("Study ",id," ",step," failed. Repeat the command to resume.")
}

if (action=="export") {
  export_bundle()
} else {
  root <- normalizePath(opt$bundle,mustWork=TRUE)
  marker <- file.path(root,"specification.txt")
  if (!file.exists(marker) || !identical(readLines(marker),"adaptive-hierarchical-calendar-v3"))
    stop("Use a new hierarchical export. Earlier shared-slope scores cannot be pooled with this analysis.")
  inputs <- read.csv(file.path(root,"inputs.csv"),colClasses="character")
  stopifnot(nrow(inputs)>0L,!anyDuplicated(inputs$path),
            all(c("specification.txt","study2-roster.csv","study2-saved.csv","study3/study3-comparison.dcf",
                  "study4-sign-reversal/provenance/published-gls/panels.csv") %in% inputs$path))
  if (!identical(unname(s2_hash(file.path(root,inputs$path))),inputs$sha256))
    stop("Frozen inputs changed or are missing. Check the transfer.")
  if (action=="run" && parallelly::availableCores(logical=FALSE)<4L)
    stop("This allocation must expose four or more physical cores.")
  if (action!="plan") {
    lock <- filelock::lock(file.path(root,"remote.lock"),timeout=0)
    if (is.null(lock)) stop("Another launcher owns this bundle.")
  }
  for (id in if (study=="all") 2:4 else as.integer(study)) {
    if (id==2L) grid_handoff(paper,root,action,cores) else {
      launch(id,action)
      if (action=="run") launch(id,"report")
    }
  }
}
