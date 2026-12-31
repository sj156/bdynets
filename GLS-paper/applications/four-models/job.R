# Loaded into the invocation's environment. Preserve all posterior checkpoints.
.study_scores <- c("MAE","RMSE","bias","total_MAE","median_MAE","CRPS","NLPD",
 "coverage","width","IS95","total_CRPS","total_coverage","total_width","total_IS95")
.study_diagnostics <- c("Rhat","ESS_bulk","ESS_tail")
publish <- function(x,p) {
  tmp <- tempfile(".publish-",dirname(p))
  saveRDS(x,tmp)
  stopifnot(file.rename(tmp,p))
}
blank <- function(a,status,note=""){
  r <- a[c("app","panel","method","profile","seed")]
  r$status <- status
  for(k in c("n","origins",.study_scores,.study_diagnostics,"seconds")) r[[k]] <- NA_real_
  r$note <- note
  r
}
model_control <- function(a) {
  stopifnot(a$method %in% study_bayes)
  family <- if(startsWith(a$method,"nb-")) "nb" else "poisson"
  dynamic <- a$app!="chicago"
  bdynets::gls_adaptive_control(n_iter=a$iterations,burn_mcmc=a$warmup,thin=a$thin,n_chains=a$chains,
         expanded=TRUE,likelihood=family,seed=a$seed,graph_weighting=TRUE,
         projected_scale=log(2)/qnorm(.975),discount_grid=c(.90,.95,.98,.995),
         dynamic_shrinkage=dynamic,innovation_reference=if(dynamic).95 else NULL,
         nb_size_prior=if(family=="nb")"epinow2" else NULL,
         graph_ar=0,level_ar=0,re_ar=0,common_shrinkage=FALSE,
         matched=if(a$method%in%c("gls","nb-gls")) "GLS" else "RE-GLS",
         work_prior="adaptive",progress_every=min(a$iterations,500L))
}
# Keep a cumulative wall clock for each completed or interrupted attempt.
# Each chain also records its initialization and sampling times separately.
timed_phase <- function(folder,name,expr) {
  path <- file.path(folder,"timing.rds")
  times <- if(file.exists(path))readRDS(path) else list()
  start <- proc.time()[[3L]]
  on.exit({
    prior <- if(is.null(times[[name]]))0 else times[[name]]
    times[[name]] <- prior+(proc.time()[[3L]]-start)
    publish(times,path)
  })
  force(expr)
}

# Called only under the job lock for an explicit run. A change downstream
# of a signed fit can reuse its checkpoints. Preserve incompatible outputs
# and publish the replacement configuration last, so a retry is safe.
prepare_job <- function(a,folder) {
  cfg <- file.path(folder,"config.rds")
  current <- list(signature=a$signature,code=a$code,spec=as.list(a))
  if(file.exists(cfg)) {
    old <- readRDS(cfg)
    if(identical(old$signature,a$signature))return(invisible(NULL))
    prior <- old$spec
    if(!a$method%in%study_bayes || is.null(prior$fit_key) || !identical(prior$fit_key,a$fit_key) ||
       !identical(prior$signature,old$signature) || !identical(prior$code,old$code) ||
       !identical(old$signature,study_signature(old$code,a$profile,a$job,a$sha256)) ||
       !identical(old$code,hash_text(c(prior$fit_key,prior$diagnostic_key,prior$forecast_key,prior$score_key))))
      stop("Changed or unverified job, use a new output directory")
    changed <- c("receipt.rds","result.rds","failure.rds",
                 if(!identical(prior$diagnostic_key,a$diagnostic_key))"diagnostics",
                 if(!identical(prior$forecast_key,a$forecast_key))c("forecast","prediction.rds"),
                 if(!identical(prior$score_key,a$score_key))"scores")
    history <- tempfile(paste0(substr(old$signature,1,16),"-"),file.path(folder,"history"))
    stopifnot(dir.create(history,recursive=TRUE),file.copy(cfg,history))
    for(name in changed) {
      path <- file.path(folder,name)
      if(file.exists(path))stopifnot(file.rename(path,file.path(history,name)))
    }
    message("Reusing compatible fit. Previous outputs archived in ",history)
  }
  publish(current,cfg)
}

sample_job <- function(d,a,folder) {
  cfg <- model_control(a)
  store <- file.path(folder,"chainstore")
  workers <- min(a$chains,cores)
  if(profile=="full" && (a$chains!=study_budget(profile)$chains ||
                          bdynets:::.agls_worker_count(a$chains,workers)!=workers))
    stop("Unexpected chain count or insufficient workers for this method.")
  memory_check()
  pp <- d$pairs
  f <- timed_phase(folder,"fit",bdynets::gls_fit_adaptive(d$Y,d$graph,d$Q,d$tr,control=cfg,max_workers=workers,
       pairs=pp,lag_counts=d$lag_counts,history=d$history,checkpoint_dir=store,
       checkpoint_every=a$checkpoint,resume=file.exists(file.path(store,"run.rds"))))
  publish(f,file.path(folder,"fit.rds"))
  states <- file.path(store,sprintf("chain-%04d",seq_len(a$chains)),
                      sprintf("state-%010d.rds",a$iterations))
  state_hash <- unname(tools::md5sum(c(file.path(store,"run.rds"),states)))
  stopifnot(!anyNA(state_hash))
  publish(list(key=study_signature(a$fit_key,a$profile,a$job,a$sha256),hash=state_hash),
          file.path(folder,"fit.receipt"))
  if(profile=="full"){
    pids <- vapply(f$chains,"[[",0,"worker_pid")
    stopifnot(length(pids)==a$chains,f$max_workers==workers,length(unique(pids))==workers)
  }
  f
}

bayes_job <- function(d,a,folder,sampled=NULL) {
  if(is.null(sampled)){
    f <- sample_job(d,a,folder)
  } else {
    # Only accept a handoff from this invocation, with the job lock reacquired.
    path <- file.path(folder,"fit.rds")
    stopifnot(identical(a$signature,sampled$signature),identical(sha(path),sampled$hash))
    f <- readRDS(path)
  }
  seed <- a$seed
  cfg <- f$control
  workers <- cores
  chain_times <- lapply(f$chains,"[[","timing")
  memory_check()
  ids <- study_forecast_ids(a)
  detail <- timed_phase(folder,"diagnostics",check_matched_draws(f,folder,workers,draw_ids=ids))
  dg <- detail$diagnostics
  detail$diagnostics <- NULL
  memory_check()
  p <- timed_phase(folder,"forecast",predict_study(f,d,ids,seed+20000L,workers,folder,block_limit=if(profile=="full")20L else 2L))
  stopifnot(identical(as.integer(p$draws),ids))
  ix <- p[c("draws","chunks","chunk_draws","chunk_sha256")]
  key <- study_signature(a$forecast_key,a$profile,a$job,a$sha256)
  publish(list(key=key,index=ix,hash=digest::digest(list(key,ix),algo="sha256")),
          file.path(folder,"prediction.rds"))
  # Check the integrated means before any score that might be insensitive to tails.
  u <- p$rate_moments
  stopifnot(is.finite(u$max_variance),u$max_variance>=0)
  stopifnot(all(is.finite(p$mean)),all(p$mean>0),all(is.finite(u$max_share)),
            max(abs(apply(u$chain_mean,c(1,2),mean)/p$mean-1))<1e-8)
  chain_scores <- t(vapply(seq_len(a$chains),function(j)mean_scores(d,u$chain_mean[,,j])[c("RMSE","bias")],
                           c(RMSE=0,bias=0)))
  detail$forecast_by_chain <- chain_scores
  detail$peak_share <- max(u$max_share[d$mask])
  detail$max_log_variance <- u$max_variance
  detail$spread <- diff(range(chain_scores[,"RMSE"]))/max(1e-12,mean_scores(d,p$mean)[["RMSE"]])
  rm(f)
  memory_check()
  dp <- timed_phase(folder,"scoring",posterior_scores(d,p,folder,workers))
  list(mu=p$mean,metadata=list(control=cfg,draws=ids,diagnostics=dg,detail=detail,
          wall_seconds=readRDS(file.path(folder,"timing.rds")),chain_seconds=chain_times,
          prediction_seed=seed+20000L),distribution=dp,prediction=p)
}
run_one <- function(a,folder,sample_only=FALSE,sampled=NULL) {
  signature <- a$signature; code <- a$code
  path <- file.path(folder,"result.rds")
  rs <- file.path(folder,"receipt.rds")
  if(action!="run" && file.exists(rs))return(read_result(a,folder)$row)
  if(action!="run") {
    log <- file.path(folder,"failure.rds")
    if(file.exists(log))return(blank(a,"failed",readRDS(log)))
    return(blank(a,"pending","No verified result"))
  }
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  lock <- filelock::lock(file.path(folder,"job.lock"),timeout=0)
  if(is.null(lock))stop("Job already active in ",folder)
  on.exit(filelock::unlock(lock))
  if(file.exists(rs) && identical(readRDS(rs)$signature,signature))return(read_result(a,folder)$row)
  if(file.exists(rs) && !file.exists(file.path(folder,"config.rds")))stop("Missing job configuration")
  prepare_job(a,folder)
  tryCatch({
    t0 <- proc.time()[3]
    m <- a$method
    input <- file.path(data,paste0(a$panel,".rds"))
    stopifnot(identical(sha(input),a$sha256))
    d <- readRDS(input)
    stopifnot(d$app==a$app,d$name==a$name)
    if(m%in%study_bayes){
      if(sample_only){
        fit <- sample_job(d,a,folder)
        return(list(signature=signature,hash=sha(file.path(folder,"fit.rds")),
                    pids=vapply(fit$chains,"[[",0,"worker_pid"),
                    seconds=as.numeric(proc.time()[3]-t0)))
      }
      x <- bayes_job(d,a,folder,sampled)
    } else {
      train <- d
      train$Y[-d$tr,] <- NA_real_
      x <- if(m%in%study_neural)run_neural(train,m,profile,a$seed,cores,folder,root) else
        if(m%in%study_refs) list(mu=if(m=="seasonal")d$seasonal else d$lag_counts[["1"]][d$te,,drop=FALSE],
             metadata=list(method=m,deterministic=TRUE)) else run_count(train,m,profile,a$seed,cores)
    }
    s <- mean_scores(d,x$mu)
    note <- if(profile=="smoke")"Smoke test only"
    meta <- x$metadata
    if(m %in% study_bayes){
      dg <- subset(meta$diagnostics,parameter!="discount")
      extreme <- function(x,fun)if(any(is.finite(x)))fun(x[is.finite(x)]) else NA_real_
      s <- c(s,x$distribution$metrics,Rhat=extreme(dg$Rhat,max),
        ESS_bulk=extreme(dg$ESS_bulk,min),ESS_tail=extreme(dg$ESS_tail,min))
      cutoff <- if(profile=="full")c(1.01,400,200) else c(1.05,100,100)
      undef <- !is.finite(dg$Rhat+dg$ESS_bulk+dg$ESS_tail)
      bad <- !undef & (dg$Rhat>cutoff[1]|dg$ESS_bulk<cutoff[2]|dg$ESS_tail<cutoff[3])
      if(any(bad))note <- c(note,paste("Check mixing of",paste(dg$parameter[bad],collapse=", ")))
      extra <- meta$detail$terms
      if(nrow(extra)){
        bad_terms <- with(extra, !is.finite(Rhat+bulk+tail) | Rhat>cutoff[1] | bulk<cutoff[2] | tail<cutoff[3])
        if(any(bad_terms)) note <- c(note,paste(sum(bad_terms),"effective lag summaries flagged"))
      }
      od <- meta$detail$odds
      if (length(od) && (any(!is.finite(od)) || any(od*c(1,-1,-1)>cutoff*c(1,-1,-1))))
        note <- c(note,"Check conditional discount odds")
      if(any(undef))note <- c(note,paste("Undefined diagnostic for",paste(dg$parameter[undef],collapse=", ")))
      splits <- meta$detail$discount_splits
      if(any(!is.finite(splits$Rhat+splits$ESS))||any(splits$minimum_switches==0L)||
         any(splits$Rhat>cutoff[1]|splits$ESS<cutoff[2]))
        note <- c(note,"Check cumulative discount mixing")
      if(any(rowSums(meta$detail$counts)==0L))note <- c(note,"Unvisited discount grid point")
      if(max(rowSums(meta$detail$counts))/sum(meta$detail$counts)>.95)
        note <- c(note,"More than 95% of draws at one discount")
      if(meta$detail$peak_share>=.5||meta$detail$spread>.05)
        note <- c(note,"Check predictive mean stability")
      if(nrow(extra)){
        # Include all identified lag summaries and conditional odds. The tied
        # discount itself is assessed separately with cumulative indicators.
        s["Rhat"] <- extreme(c(s["Rhat"],extra$Rhat,od["Rhat"]),max)
        s["ESS_bulk"] <- extreme(c(s["ESS_bulk"],extra$bulk,od["bulk"]),min)
        s["ESS_tail"] <- extreme(c(s["ESS_tail"],extra$tail,od["tail"]),min)
      }
    } else if(m %in% study_neural) {
      if(meta$epoch==meta$epoch_cap)note <- c(note,"Best epoch reached cap")
    } else if(!m%in%study_refs) {
      prob <- plugin_scores(d,x$mu)
      if(!length(prob)) prob <- c(median_MAE=NA_real_,CRPS=NA_real_,NLPD=NA_real_)
      s <- c(s,prob)
      if(!is.null(meta$kkt_recovery) && nrow(meta$kkt_recovery))note <- c(note,"KKT recovery used")
      if(isTRUE(meta$unstable))note <- c(note,"Unstable count fit",meta$warnings)
      if(!is.finite(s["NLPD"]))note <- c(note,"Nonfinite or unavailable plug-in log score")
    }
    row <- blank(a,if(length(note))"warning" else "ok",
                 paste(c(if(m=="pnar")paste("Selected",meta$selected),note),collapse=" | "))
    stopifnot(all(names(s)%in%names(row)))
    row[names(s)] <- as.list(s)
    row$seconds <- as.numeric(proc.time()[3]-t0) + if(is.null(sampled))0 else sampled$seconds
    publish(list(signature=signature,row=row,result=x,session=sessionInfo(),time=Sys.time(),
                 observed=d$Y[d$te,,drop=FALSE],mask=d$mask,time_labels=d$time[d$te]),path)
    stopifnot(identical(readRDS(path)$row,row))
    publish(list(signature=signature,row=row,digest=sha(path)),rs)
    read_result(a,folder)$row
  },error=function(e){
    publish(conditionMessage(e),file.path(folder,"failure.rds"))
    stop(e)
  })
}
