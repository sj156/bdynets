# Regression checks for Study 3 parallel dispatch and native Study 4 job records.
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
root <- dirname(dirname(dirname(normalizePath(gsub("~+~"," ",script,fixed=TRUE)))))
shared <- file.path(root,"experiments")
for(name in c("designs.R","methods.R","external.R","workflow.R","panel-schedule.R"))
  source(file.path(shared,name))
stopifnot(identical(experiment_chain_schedule("03-surges","full"),
  list(n_chains=4L,n_iter=15000L,burn_mcmc=5000L,thin=1L)))
# The surge dispatcher must reach R neural forecasts and preserve event-window scoring.
panel <- surge_panel("local-off-transmit-on","smoke",765L)
original_native <- study1_neural_forecast
original_external <- external_forecast
original_runtime <- study1_torch_runtime
called <- FALSE
study1_neural_forecast <- function(method,panel,profile,seed,dir) {
  called <<- TRUE
  list(mean=panel$Y[panel$split$test,,drop=FALSE]+.5)
}
external_forecast <- function(...) stop("Historical external adapter must not run for Study 3 WaveNet.")
result <- environment(surge_fit_runner)$fit_experiment_method(
  "graph-wavenet",panel,"smoke",13L,tempdir())
stopifnot(called,identical(names(result),"graph-wavenet"),is.data.frame(result[[1L]]))
study1_torch_runtime <- function() list(implementation="R torch",version="test",device="cpu")
signature <- environment(surge_fit_runner)$experiment_job_identity(shared,
  experiment_catalog[["03-surges"]],experiment_runtime(),character())
id <- signature("graph-wavenet","smoke",13L,list(cores=1L),tempdir())
stopifnot(id$details$external$torch$implementation=="R torch",
          !any(grepl("[.]py$",names(id$details$external$files))))
study1_neural_forecast <- original_native
external_forecast <- original_external
study1_torch_runtime <- original_runtime

here <- file.path(shared,"04-sign-reversal")
for(name in c("options","io","data","schedule","gls","competitors","report"))
  sys.source(file.path(here,paste0("driver-",name,".R")),envir=globalenv())
entry <- file.path(root,"tools","study4-gls.R")
cfg <- s4_options("gls",entry,character())
other <- s4_options("competitors",entry,character())
stopifnot(nrow(s4_tasks(cfg))==200L,length(cfg$methods)==1L,
  nrow(s4_tasks(other))*length(other$methods)==1200L,
  identical(cfg$output,other$output),identical(cfg$data_root,other$data_root))
for(cores in c(1L,2L,9L,12L)) {
  cfg$cores<-cores;cap<-s4_capacity(cfg,200L)
  stopifnot(cap$slots*cap$per<=cores,cap$slots*cap$per<=cap$detected)
}
bad <- function(expr) tryCatch({force(expr);""},error=function(e) conditionMessage(e))
stopifnot(nzchar(bad(s4_options("gls",entry,"--arm=gls"))),
  nzchar(bad(s4_options("gls",entry,"--replicate=101"))))
tmp <- tempfile("study-driver-tests-");dir.create(tmp)
# A retired plotting script can change the script set, never the fit or its inputs.
local({
  before <- list(runtime=list(scripts=c("sampler","plot","scores")),seed=1L)
  after <- list(runtime=list(scripts=c("scores","sampler")),seed=1L)
  key <- function(x) digest::digest(paste(sort(x$runtime$scripts,method="radix"),collapse=","),
                                   algo="sha256",serialize=FALSE)
  write.csv(data.frame(source="experiments/04-sign-reversal/script-set",
                       previous=key(before),current=key(after)),
            file.path(tmp,"layout-source-ids.csv"),row.names=FALSE)
  match_job <- function(x) s4_same_identity(before,x,file.path(tmp,"study"))
  stopifnot(match_job(after),!match_job(modifyList(after,list(seed=2L))))
  after$runtime$scripts[2L] <- "changed-sampler"
  stopifnot(!match_job(after))
})
cfg$output<-tmp;cfg$runtime<-list(implementation="test");cfg$profile<-"smoke";cfg$reps<-1L
case <- file.path(s4_rep(tmp,1L),"rho-015");dir.create(case,recursive=TRUE)
saveRDS("synthetic panel",file.path(case,"panel.rds"))
saveRDS("synthetic truth",file.path(case,"truth.rds"))
calls <- 0L
work <- function() {calls<<-calls+1L;saveRDS(7,file.path(case,"score.rds"));"score.rds"}
s4_stage(cfg,case,"pnar-1",work)
s4_stage(cfg,case,"pnar-1",function() stop("Must reuse verified outputs."))
stopifnot(calls==1L)
saveRDS(8,file.path(case,"score.rds"))
stopifnot(grepl("Cached outputs changed",bad(s4_stage(cfg,case,"pnar-1",work)),fixed=TRUE))
# Incomplete and mixed-version studies must stop before any report/model call.
original_script <- s4_script
s4_script <- function(...) stop("Should not execute a report on inconsistent records.")
unlink(file.path(case,"run-records","pnar-1","job.rds"))
stopifnot(grepl("Incomplete study",bad(s4_report(cfg)),fixed=TRUE))
for(id in cfg$cases) {
  folder<-file.path(s4_rep(tmp,1L),id);dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  saveRDS("panel",file.path(folder,"panel.rds"));saveRDS("truth",file.path(folder,"truth.rds"))
  saveRDS("score",file.path(folder,"score.rds"))
  for(method in c("gls",other$methods)) {
    identity<-list(profile="smoke",runtime="same",method=method,
      inputs=s4_hash(setNames(file.path(folder,c("panel.rds","truth.rds")),c("panel.rds","truth.rds"))))
    if(id=="rho-030"&&method=="pnar-1") identity$runtime<-"different"
    s4_save(list(status="complete",identity=identity,
      hashes=s4_hash(setNames(file.path(folder,"score.rds"),"score.rds"))),
      file.path(folder,"run-records",method,"job.rds"))
  }
}
stopifnot(grepl("Incompatible method versions",bad(s4_report(cfg)),fixed=TRUE))
s4_script <- original_script
unlink(tmp,recursive=TRUE)
cat("Study 3/4 tests passed: native dispatch, full chain schedule, task/core counts, reuse, artifact checks and incomplete/mixed-version report guards.\n")
