# Retain the existing paper's scoring, uncertainty units and figures.
s4_report <- function(config) {
  if(!identical(sort(config$cases),sort(c("rho-015","rho-020","rho-025","rho-030"))) ||
     !identical(sort(config$reps),seq.int(min(config$reps),max(config$reps))))
    stop("The paper report needs all four strengths and a contiguous replicate range.")
  rows<-versions<-list()
  for(rep in config$reps) for(id in config$cases)
    for(method in c("gls","poisson-lasso","pnar-1","pnar-2","pdp","sa-pgss","graph-wavenet")) {
      case<-s4_case(s4_rep(config$output,rep),id)
      file<-file.path(s4_records(case),method,"job.rds")
      job<-if(file.exists(file)) readRDS(file) else NULL
      status<-if(is.null(job)) "missing" else job$status
      if(status=="complete") {
        if(method=="gls" && !is.null(job$identity$sampling) &&
           !identical(job$identity$sampling,s4_chain_schedule(config$profile)))
          stop("Changed GLS sampling settings: ",case,"; use a matching output root.")
        inputs<-s4_hash(setNames(s4_inputs(case),c(s4_data_name(),"truth.rds")))
        if(!identical(job$identity$inputs,inputs) || job$identity$profile!=config$profile ||
           !identical(job$hashes,s4_hash(setNames(file.path(case,names(job$hashes)),names(job$hashes)))))
          stop("Changed inputs, profile or scored outputs: ",case," / ",method)
        key <- job$identity[setdiff(names(job$identity),c("inputs","replicate","seed"))]
        versions[[method]] <- c(versions[[method]],digest::digest(key,algo="sha256"))
      }
      rows[[length(rows)+1L]]<-data.frame(replicate=rep,case=id,method=method,status=status,
        error=if(!is.null(job$error)) job$error else "")
    }
  summary<-file.path(config$output,if(s4_flat()) "reports" else "summary",sprintf("rep-%03d-%03d",min(config$reps),max(config$reps)))
  dir.create(summary,recursive=TRUE,showWarnings=FALSE)
  lock<-s4_lock(file.path(summary,"report.lock"));on.exit(filelock::unlock(lock))
  jobs<-do.call(rbind,rows)
  write.csv(jobs,file.path(summary,"jobs.csv"),row.names=FALSE)
  write.csv(jobs[jobs$status!="complete",,drop=FALSE],file.path(summary,"failures.csv"),row.names=FALSE)
  if(any(jobs$status!="complete")) stop("Incomplete study; inspect jobs.csv and failures.csv before summarizing.")
  if(any(vapply(versions,function(x) length(unique(x))!=1L,logical(1))))
    stop("Incompatible method versions across panels; keep different R or model implementations separate.")
  for(rep in config$reps) s4_script(config,"score_paper_forecasts.R",s4_rep(config$output,rep),
    file.path(summary,sprintf("score-%03d.log",rep)))
  s4_script(config,"summarize_replicates.R",c(config$output,min(config$reps),max(config$reps),summary),
    file.path(summary,"forecast-summary.log"))
  # Structural scripts read the selected method subdirectory through the same environment.
  s4_script(config,"plot_structure_replicates.R",
    c(config$output,min(config$reps),max(config$reps),file.path(summary,"structural-recovery.csv")),
    file.path(summary,"structure-summary.log"))
  message("Joint report and figures: ",summary)
}
