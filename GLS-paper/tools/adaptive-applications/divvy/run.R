# Reproduce the selected one-step Adaptive GLS forecast from the public panel.
args <- commandArgs(TRUE)
stopifnot(all(grepl("^--[a-z-]+=.+$",args)))
opts <- setNames(sub("^--[a-z-]+=","",args),sub("=.*","",sub("^--","",args)))
stopifnot(!anyDuplicated(names(opts)),all(names(opts) %in%
  c("panel","profile","action","cores","output","data-root","graph","model")))
opt <- function(k,v) if(k %in% names(opts)) opts[[k]] else v
action <- match.arg(opt("action","plan"),c("plan","run","report"))
profile <- match.arg(opt("profile","pilot"),c("smoke","pilot","repeat","long"))
graph_ar <- match.arg(opt("graph","zero"),c("zero","estimate"))
model <- match.arg(opt("model","legacy"),c("legacy","split","split-nb"))
use_split <- model != "legacy"
panel <- opt("panel","mar")
cores <- as.integer(opt("cores","4"))
stopifnot(panel %in% tolower(month.abb[1:10]),cores %in% 1:4)
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])))
project <- normalizePath(file.path(here,"../../.."))
out <- file.path(opt("output","divvy-output"),paste(panel,profile,sep="-"))
if(use_split) out <- paste0(out,"-",model)
if(graph_ar=="estimate") out <- paste0(out,"-estimate")
result <- file.path(out,"forecast.rds")
if(action=="report") {
  z <- readRDS(result)
  stopifnot(identical(z$profile,profile),identical(z$panel,panel))
  stopifnot(identical(z$control$graph_ar,if(graph_ar=="zero") 0 else NULL))
  if (use_split) stopifnot(identical(z$model,model))
  print(z$scores,row.names=FALSE)
  print(z$diagnostics,row.names=FALSE)
  quit(status=0)
}

suppressPackageStartupMessages(library(bdynets))
source(file.path(here,"../inputs.R"))
source(file.path(project,"applications/divvy/gls/design.R"))
source(file.path(here,"model.R"))
d <- divvy_input(panel,opt("data-root",file.path(project,"applications/divvy/workstation")))
Q <- divvy_clock(d)
spec <- memory <- NULL
if (use_split) {
  spec <- divvy_demand(d)
  if (model=="split") spec$huber <- .20
  memory <- divvy_memory(d)
}
seed <- as.integer(800000+match(panel,tolower(month.abb))*1000+
                   switch(profile,"repeat"=100000,long=200000,0))
n <- switch(profile,smoke=24L,long=2400L,800L)
cfg <- gls_adaptive_control(n_chains=4L,n_iter=n,burn_mcmc=n%/%2L,
  thin=max(1L,n%/%200L),likelihood=if(use_split)"split" else "nb",expanded=TRUE,seed=seed,
  progress_every=100L,graph_ar=if(graph_ar=="zero") 0 else NULL)
print(data.frame(panel,profile,model,graph_ar,seed,cores,chains=4L,sweeps=n,terms=nrow(d$pairs),
    predictors=ncol(Q),train=length(d$tr),test=length(d$te)),row.names=FALSE)
if(action=="plan") quit(status=0)

dir.create(out,recursive=TRUE,showWarnings=FALSE)
lock <- filelock::lock(file.path(out,"pilot.lock"),timeout=1000)
if(is.null(lock)) stop("Another run is using this output.")
if(file.exists(result)) stop("Forecast exists. Use --action=report or a fresh --output directory.")
ck <- file.path(out,"chains")
fit <- gls_fit_adaptive(d$Y,d$graph,Q,d$tr,pairs=d$pairs,lag_counts=d$lag_counts,
    control=cfg,total=spec,history=memory,max_workers=cores,checkpoint_dir=ck,checkpoint_every=min(n,100L),
    resume=file.exists(file.path(ck,"run.rds")))
pr <- predict(fit,rows=d$te,seed=seed+20000L,max_workers=cores)
stopifnot(identical(as.integer(pr$rows),as.integer(d$te)),all(is.finite(pr$mean)))
native <- pr$mean
if (use_split) {
  target <- pr$total_mean
  stopifnot(max(abs(rowSums(native)-target))<1e-8)
  points <- list(native=native)
} else {
  target <- divvy_total(d)
  points <- list(native=native, total=native*(target/rowSums(native)),
                 adjusted=divvy_allocate(d,native,target))
}
truth <- d$Y[d$te,]
scores <- do.call(rbind,lapply(names(points),function(k){
  e <- points[[k]]-truth
  data.frame(rule=k,MAE=mean(abs(e)),RMSE=sqrt(mean(e^2)))
}))
z <- list(panel=panel,profile=profile,model=model,control=cfg,time=d$time[d$te],
          forecast_seed=seed+20000L,points=points,target=target,truth=truth,
          scores=scores,diagnostics=gls_diagnostics(fit),session=sessionInfo())
bdynets_atomic_write(result,function(path)saveRDS(z,path))
print(scores,row.names=FALSE)
