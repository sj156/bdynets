# Small fixed entry points load separate planning, data, fit and report modules.
s4_main <- function(group,entry,args,family=FALSE) {
  here<-file.path(dirname(dirname(entry)),"experiments","04-sign-reversal")
  for(name in c("options","io","data","schedule","gls","competitors","report"))
    sys.source(file.path(here,paste0("driver-",name,".R")),envir=environment(s4_main))
  task<-args[startsWith(args,"--task=")]
  if(length(task)) {
    if(length(args)!=1L) stop("Internal worker takes one task file.")
    value<-readRDS(sub("^--task=","",task))
    if(value$config$entry!=entry || value$config$group!=group) stop("Worker entry mismatch.")
    .libPaths(value$config$libraries)
    return(s4_worker(value$config,value$replicate,value$case))
  }
  models <- args[startsWith(args,"--model=")]
  if (group %in% c("gls","report") && (!length(models) || identical(models,"--model=both"))) {
    args <- args[!startsWith(args,"--model=")]
    vanilla <- s4_options(group,entry,c(args,"--model=vanilla"))
    if (group=="report" || vanilla$action=="report") {
      family_report <- vanilla
      family_report$model <- "both"
      s4_report(family_report)
      all_strengths <- length(vanilla$cases)==4L &&
        identical(sort(vanilla$reps),seq.int(min(vanilla$reps),max(vanilla$reps)))
      if (all_strengths) {
        external <- c("poisson-lasso","pnar-1","pnar-2","pdp","sa-pgss","graph-wavenet")
        records <- unlist(lapply(vanilla$reps,function(r) lapply(vanilla$cases,function(id)
          file.path(s4_records(s4_case(s4_rep(vanilla$output,r),id)),external,"job.rds"))))
        if (all(file.exists(records)) && all(vapply(records,function(p)
              identical(readRDS(p)$status,"complete"),logical(1)))) {
          Sys.setenv(BDYNETS_REVERSAL_METHODS=s4_method_dir(vanilla))
          s4_report(vanilla)
        }
      }
      return(invisible(NULL))
    }
    s4_main(group,entry,c(args,"--model=vanilla"),family=TRUE)
    if(vanilla$action!="data") s4_main(group,entry,c(args,"--model=adaptive"),family=TRUE)
    return(invisible(NULL))
  }
  config<-s4_options(group,entry,args)
  config$family <- family
  if(group=="report") config$action<-"report"
  if(config$action=="report") {
    Sys.setenv(BDYNETS_REVERSAL_METHODS=s4_method_dir(config))
    return(s4_report(config))
  }
  tasks<-s4_tasks(config);cap<-s4_capacity(config,nrow(tasks));s4_plan(config,tasks,cap)
  if(config$action=="plan") return(invisible(NULL))
  missing<-c("bdynets","filelock","digest","processx")[!vapply(c("bdynets","filelock","digest","processx"),
    requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)) stop("Run GLS-paper/setup_environment.R; missing ",paste(missing,collapse=", "))
  if(group=="competitors"&&config$action=="run") {
    if("graph-wavenet" %in% config$methods) s4_neural_code(config)$study1_torch_runtime()
    if(any(c("poisson-lasso","pdp") %in% config$methods)&&!requireNamespace("glmnet",quietly=TRUE))
      stop("Run GLS-paper/setup_environment.R --sign-reversal.")
  }
  config$runtime<-s4_runtime(config)
  s4_schedule(config,tasks,cap)
}
