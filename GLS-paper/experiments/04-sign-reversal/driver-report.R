# Retain the existing paper's scoring, uncertainty units and figures.
s4_report <- function(config) {
  adaptive <- identical(config$model,"adaptive")
  family <- identical(config$model,"both")
  if(!family && !adaptive && (!identical(sort(config$cases),sort(c("rho-015","rho-020","rho-025","rho-030"))) ||
     !identical(sort(config$reps),seq.int(min(config$reps),max(config$reps)))))
    stop("The paper report needs all four strengths and a contiguous replicate range.")
  rows<-versions<-scores<-list()
  methods <- if(family) c("gls","adaptive-gls") else if(adaptive) "adaptive-gls" else
    c("gls","poisson-lasso","pnar-1","pnar-2","pdp","sa-pgss","graph-wavenet")
  for(rep in config$reps) for(id in config$cases)
    for(method in methods) {
      case<-s4_case(s4_rep(config$output,rep),id)
      file<-file.path(s4_records(case),method,"job.rds")
      job<-if(file.exists(file)) readRDS(file) else NULL
      status<-if(is.null(job)) "missing" else job$status
      if(status=="complete") {
        if (method %in% c("gls","adaptive-gls") && !is.null(job$identity$selection) &&
            !identical(job$identity$selection,bdynets:::.gls_launcher_selection()))
          stop("Selection setting differs from saved scores in ", case)
        if(method %in% c("gls","adaptive-gls") && !is.null(job$identity$sampling) &&
           !identical(job$identity$sampling,s4_chain_schedule(config$profile)))
          stop("Changed GLS sampling settings: ",case,"; use a matching output root.")
        inputs<-s4_hash(setNames(s4_inputs(case),c(s4_data_name(),"truth.rds")))
        if(!identical(job$identity$inputs,inputs) || job$identity$profile!=config$profile ||
           !identical(job$hashes,s4_hash(setNames(file.path(case,names(job$hashes)),names(job$hashes)))))
          stop("Changed inputs, profile or scored outputs: ",case," / ",method)
        if (adaptive || family) {
          stopifnot(identical(job$identity$method, method),
                    identical(job$identity$sampling, s4_chain_schedule(config$profile)))
          type <- if (method=="gls") "dynamic" else "adaptive"
          if (method=="adaptive-gls" && !identical(job$identity$specification,"adaptive-hierarchical-calendar-v3"))
            stop("Adaptive specification differs: ",case)
          dest <- s4_gls_dir(case,s4_method_dir(config),type)
          values <- read.csv(file.path(dest,"scores.csv"))
          if (method=="gls" && !"mean_neg_log_prob" %in% names(values)) {
            # Replay the archived posterior into its own report directory when
            # the original scorer saved only MAE and deviance.
            replay <- file.path(case,"family-score-replay")
            s4_script(config,"score_gls.R",c(file.path(case,s4_data_name()),type,
              if(config$profile=="full") "formal" else "smoke",replay),file.path(replay,"score.log"))
            updated <- read.csv(file.path(replay,"scores.csv"))
            stopifnot(isTRUE(all.equal(values$test_MAE,updated$test_MAE,tolerance=1e-8)))
            values <- updated
          }
          values <- values[values$decision %in% c("continuous","paired_1se"),,drop=FALSE]
          expected <- c("continuous", if (!identical(job$identity$selection,"amplitude")) "paired_1se")
          stopifnot(setequal(values$decision,expected),!anyDuplicated(values$decision))
          values$model <- if(method=="gls") "vanilla" else "adaptive"
          values$method <- ifelse(values$decision=="continuous","GLS","GLSS")
          scores[[length(scores)+1L]] <- data.frame(replicate=rep,case=id,values)
        }
        key <- job$identity[setdiff(names(job$identity),c("inputs","replicate","seed"))]
        versions[[method]] <- c(versions[[method]],digest::digest(s4_identity_key(key,config$here),algo="sha256"))
      }
      rows[[length(rows)+1L]]<-data.frame(replicate=rep,case=id,method=method,status=status,
        error=if(!is.null(job$error)) job$error else "")
    }
  summary<-file.path(config$output,if(s4_flat()) "reports" else "summary",sprintf("rep-%03d-%03d",min(config$reps),max(config$reps)))
  if (family) summary <- file.path(summary,"gls-family")
  if (adaptive) summary <- file.path(summary,"adaptive")
  dir.create(summary,recursive=TRUE,showWarnings=FALSE)
  lock<-s4_lock(file.path(summary,"report.lock"));on.exit(filelock::unlock(lock))
  jobs<-do.call(rbind,rows)
  write.csv(jobs,file.path(summary,"jobs.csv"),row.names=FALSE)
  write.csv(jobs[jobs$status!="complete",,drop=FALSE],file.path(summary,"failures.csv"),row.names=FALSE)
  if(any(jobs$status!="complete")) stop("Incomplete study; inspect jobs.csv and failures.csv before summarizing.")
  if(any(vapply(versions,function(x) length(unique(x))!=1L,logical(1))))
    stop("Incompatible method versions across panels; keep different R or model implementations separate.")
  if (adaptive || family) {
    values <- do.call(rbind,scores)
    write.csv(values,file.path(summary,"scores-by-replicate.csv"),row.names=FALSE)
    groups <- c("case","model","method","decision")
    measures <- setdiff(names(values),c(groups,"replicate"))
    tab <- do.call(rbind,lapply(split(values,values[groups],drop=TRUE),function(rows) {
      do.call(rbind,lapply(measures,function(metric) {
        x <- rows[[metric]]
        data.frame(rows[1L,groups,drop=FALSE],metric=metric,n=length(x),
                   mean=mean(x),sd=sd(x),MCSE=sd(x)/sqrt(length(x)))
      }))
    }))
    write.csv(tab,file.path(summary,"score-summary.csv"),row.names=FALSE)
    if (family) {
      id <- c("replicate","case","method","decision")
      paired <- merge(values[values$model=="adaptive",c(id,measures)],
                      values[values$model=="vanilla",c(id,measures)],by=id,suffixes=c(".adaptive",".vanilla"))
      stopifnot(nrow(paired)*2L==nrow(values),!anyDuplicated(paired[id]))
      delta <- paired[id]
      for(m in measures) delta[[m]] <- paired[[paste0(m,".adaptive")]] - paired[[paste0(m,".vanilla")]]
      write.csv(delta,file.path(summary,"adaptive-minus-vanilla-by-replicate.csv"),row.names=FALSE)
    }
    message("Verified GLS family scores: ",summary)
    return(invisible(tab))
  }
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
