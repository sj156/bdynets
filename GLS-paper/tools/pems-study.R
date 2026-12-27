#!/usr/bin/env Rscript
# PeMS using GLS, adaptive GLS and the vanilla GLSS projection.
script <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE))
if (!file.exists(script)) script <- gsub("~+~"," ",script,fixed=TRUE)
script <- normalizePath(script,mustWork=TRUE)
paper <- dirname(dirname(script))
app <- file.path(paper,"applications","pems")
study <- file.path(app,"study")
args <- commandArgs(TRUE)
if (any(!grepl("^--[a-z-]+=.+$",args))) stop("Use --name=value options.")
opts <- setNames(as.list(sub("^--[^=]+=","",args)),sub("^--([^=]+)=.*","\\1",args))
if (anyDuplicated(names(opts)) || any(!names(opts) %in% c("action","results-dir","cores","profile","seed","library","model")))
  stop("Use --action, --profile, --results-dir, --model, --cores, --seed and --library at most once.")
arg <- function(k,default) if (is.null(opts[[k]])) default else opts[[k]]
action <- arg("action","plan")
profile <- arg("profile","pilot")
if (profile=="publication") profile <- "full"
if (!action %in% c("data","plan","run","report")) stop("Choose data, plan, run or report.")
if (!profile %in% c("smoke","pilot","pilot-long","full")) stop("Unknown profile.")
model <- arg("model","both")
if (!model %in% c("vanilla","adaptive","both")) stop("Choose vanilla, adaptive or both.")
if (action=="report" && model!="both") stop("Omit --model for the joint report.")
parent <- path.expand(arg("results-dir",file.path(dirname(paper),"results","pems",profile)))
if (!grepl("^(/|[A-Za-z]:[/\\\\])",parent)) stop("Use an absolute results parent.")
cores <- arg("cores",if (profile=="full") "10" else "3")
if (!grepl("^[1-9][0-9]*$",cores) || as.numeric(cores)>.Machine$integer.max) stop("Invalid --cores.")
seed <- arg("seed","20260904")
Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1",
           MKL_NUM_THREADS="1",BLIS_NUM_THREADS="1")
source(file.path(paper,"setup_environment.R"))
setup_gls_environment(dirname(paper),check=TRUE,lib=opts$library)
source(file.path(app,"../results.R"))
source(file.path(app,"cli.R"))
source(file.path(study,"panel.R"))
source(file.path(study,"projection.R"))
source(file.path(study,"run.R"))
source(file.path(study,"report.R"))
# Use the same input, checkpoint, and prediction files as the existing parents.
arm <- function(task,id="both",n=cores) pems_arm_cli("gls",script,c(paste0("--action=",task),
  paste0("--profile=",profile),paste0("--cores=",n),paste0("--seed=",seed),
  paste0("--results-dir=",parent),paste0("--model=",id)))
arm("data")
root <- normalizePath(file.path(parent,"pems"))
panel <- readRDS(file.path(root,"data.rds"))
audit <- pems_audit(panel)
settings <- pems_settings(panel)
if (action %in% c("plan","data")) {
  print(audit$split,row.names=FALSE)
  print(audit$network,row.names=FALSE)
  print(settings,row.names=FALSE)
  if (action=="plan") {
    if (model!="adaptive") message("GLS selection ", bdynets:::.gls_launcher_selection())
    if (model!="vanilla") message("Adaptive GLS with same-slot history, hierarchical calendar coefficients and count model ", bdynets:::.gls_launcher_model(), ".")
    message("No model runs for plan. Output under ",root)
  }
  invisible(pems_write_audit(root,audit,settings))
} else if (action=="run") {
  if (model!="adaptive") {
    arm("run","gls")
    if (bdynets:::.gls_launcher_selection() == "dss") invisible(pems_glss(root,panel,study,run=TRUE))
  }
  if (model!="vanilla")
    arm("run","adaptive_gls",if (.Platform$OS.type=="windows") "1" else cores)
} else {
  pems_study_report(root,panel,study,audit,settings)
}
