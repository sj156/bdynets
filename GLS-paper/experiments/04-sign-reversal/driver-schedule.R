# Bounded process scheduling; panel methods are sequential inside each worker.
s4_capacity <- function(config,n) {
  detected <- unname(parallelly::availableCores(logical=FALSE))
  budget <- min(config$cores,detected)
  per <- if(config$group=="gls"&&config$action!="data")
    min(s4_chain_schedule(config$profile)$n_chains,budget) else 1L
  list(detected=detected,budget=budget,per=per,slots=min(n,config$workers,budget%/%per))
}
s4_plan <- function(config,tasks,cap) {
  sampling <- s4_chain_schedule(config$profile)
  states <- c(new=0L,incomplete=0L,complete=0L)
  if(config$action!="data") for(i in seq_len(nrow(tasks))) for(method in config$methods) {
    file <- file.path(s4_records(s4_case(s4_rep(config$output,tasks$replicate[i]),tasks$case[i])),method,"job.rds")
    status <- if(!file.exists(file)) "new" else if(readRDS(file)$status=="complete") "complete" else "incomplete"
    states[status] <- states[status]+1L
  }
  cat(sprintf("Study 4 / %s / %s\nReplicate IDs: %s\nConditions: %s\nMethods: %s\n",
    config$group,config$profile,paste(config$reps,collapse=","),paste(config$cases,collapse=","),
    paste(config$methods,collapse=",")),
    sprintf("Condition panels: %d\nWorker tasks: %d\nMethod fits: %d\n",nrow(tasks),
      if(config$action=="data") length(config$reps) else nrow(tasks),
      if(config$action=="data") 0L else nrow(tasks)*length(config$methods)),
    sprintf("Fit records: %d new, %d incomplete, %d complete (verified before reuse)\n",
      states["new"],states["incomplete"],states["complete"]),
    sprintf("Core budget: %d available, %d requested, %d allocated\n",cap$detected,config$cores,cap$budget),
    sprintf("Schedule: up to %d panels x %d %s = up to %d active compute cores; %d reserved\n",
      cap$slots,cap$per,if(config$group=="gls"&&config$action!="data") "chain workers" else "worker",
      cap$slots*cap$per,cap$budget-cap$slots*cap$per),
    "BLAS, OpenMP and torch threads per worker: 1\n",
    if (config$group == "gls") sprintf("Count model: %s, selection: %s\n", bdynets:::.gls_launcher_model(), bdynets:::.gls_launcher_selection()),
    if(config$group=="gls") sprintf("MCMC: %d chains, %d iterations, %d warm-up, thin=%d\n",
      sampling$n_chains,sampling$n_iter,sampling$burn_mcmc,sampling$thin),
    if(config$group=="gls") sprintf("Retained draws: %d per chain, %d per fit\n",
      (sampling$n_iter-sampling$burn_mcmc)%/%sampling$thin,
      sampling$n_chains*((sampling$n_iter-sampling$burn_mcmc)%/%sampling$thin)),
    if(config$action=="data") "Data-only: generate all four strengths once per selected replicate; no model fits.\n",
    sprintf("Data: %s\nResults (both groups): %s\n",config$data_root,config$output),sep="")
}
s4_worker <- function(config,rep,id) {
  Sys.setenv(GLS_GRID_WORKERS_PER_RUN=as.character(config$per),
    BDYNETS_REVERSAL_METHODS=s4_method_dir(config),
    R_LIBS=paste(.libPaths(),collapse=.Platform$path.sep))
  s4_data(config,rep)
  if(config$action=="data") return(invisible(NULL))
  case <- s4_copy_inputs(config,rep,id)
  if(config$group=="gls") s4_gls(config,case) else s4_competitors(config,case)
}
s4_schedule <- function(config,tasks,cap) {
  if(config$action=="data") tasks<-tasks[!duplicated(tasks$replicate),,drop=FALSE]
  cap$slots<-min(cap$slots,nrow(tasks))
  queue<-tempfile("study4-queue-");dir.create(queue);children<-list()
  on.exit({
    for(p in children) if(p$is_alive()) try(p$kill_tree(),silent=TRUE)
    unlink(queue,recursive=TRUE)
  })
  env<-Sys.getenv()
  env[c("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS",
        "BLIS_NUM_THREADS","GOTO_NUM_THREADS")]<-"1"
  env["R_LIBS"]<-paste(.libPaths(),collapse=.Platform$path.sep)
  config$per<-cap$per;config$libraries<-.libPaths();next_task<-1L
  exe<-file.path(R.home("bin"),if(.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  repeat {
    active<-which(vapply(children,function(p) p$is_alive(),logical(1)))
    for(p in children) {
      code<-p$get_exit_status()
      if(!is.null(code)&&code!=0L) stop("Panel failed; see the corresponding worker log in ",config$output)
    }
    while(length(active)<cap$slots&&next_task<=nrow(tasks)) {
      task<-tasks[next_task,];case<-s4_case(s4_rep(config$output,task$replicate),task$case)
      log<-file.path(s4_records(case),paste0(if(identical(config$model,"adaptive")) "adaptive-gls" else config$group,"-worker.log"))
      dir.create(dirname(log),recursive=TRUE,showWarnings=FALSE)
      file<-file.path(queue,paste0(next_task,".rds"))
      saveRDS(list(config=config,replicate=task$replicate,case=task$case),file)
      message(sprintf("[%d/%d] replicate %d / %s",next_task,nrow(tasks),task$replicate,task$case))
      children[[next_task]]<-processx::process$new(exe,c("--vanilla",config$entry,paste0("--task=",file)),
        env=env,stdout=log,stderr="2>&1",cleanup_tree=TRUE)
      active<-c(active,next_task);next_task<-next_task+1L
    }
    if(!length(active)&&next_task>nrow(tasks)) break
    children[[active[1L]]]$wait(timeout=150L)
  }
}
