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
bayes_job <- function(d,a,folder) {
  seed <- a$seed
  cfg <- model_control(a)
  store <- file.path(folder,"chainstore")
  workers <- min(a$chains,cores)
  if(profile=="full" && (workers!=10L || bdynets:::.agls_worker_count(10L,10L)!=10L))
    stop("Ten available workers are required for a full Bayesian job. Check CPU and scheduler limits.")
  memory_check()
  pp <- d$pairs
  f <- bdynets::gls_fit_adaptive(d$Y,d$graph,d$Q,d$tr,control=cfg,max_workers=workers,
       pairs=pp,lag_counts=d$lag_counts,history=d$history,checkpoint_dir=store,
       checkpoint_every=a$checkpoint,resume=file.exists(file.path(store,"run.rds")))
  publish(f,file.path(folder,"fit.rds"))
  if(profile=="full"){
    pids <- vapply(f$chains,"[[",0,"worker_pid")
    stopifnot(f$max_workers==10L,length(unique(pids))==10L)
  }
  memory_check()
  detail <- check_matched_draws(f,folder,workers)
  dg <- detail$diagnostics
  detail$diagnostics <- NULL
  ids <- study_forecast_ids(a)
  memory_check()
  p <- predict_study(f,d,ids,seed+20000L,workers,folder,block_limit=if(profile=="full")20L else 2L)
  stopifnot(identical(as.integer(p$draws),ids))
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
  dp <- posterior_scores(d,p,folder,workers)
  list(mu=p$mean,metadata=list(control=cfg,draws=ids,diagnostics=dg,detail=detail,
          prediction_seed=seed+20000L),distribution=dp,prediction=p)
}
run_one <- function(a,folder) {
  signature <- a$signature; code <- a$code
  path <- file.path(folder,"result.rds")
  rs <- file.path(folder,"receipt.rds")
  cfgpath <- file.path(folder,"config.rds")
  if(file.exists(rs)) return(read_result(a,folder)$row)
  if(action!="run") {
    log <- file.path(folder,"failure.rds")
    if(file.exists(log))return(blank(a,"failed",readRDS(log)))
    return(blank(a,"pending","No verified result"))
  }
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  lock <- filelock::lock(file.path(folder,"job.lock"),timeout=0)
  if(is.null(lock))stop("Job already active in ",folder)
  on.exit(filelock::unlock(lock))
  if(file.exists(rs))return(read_result(a,folder)$row)
  if(file.exists(cfgpath)) {
    if(!identical(readRDS(cfgpath)$signature,signature))stop("Changed job, use a new output directory")
  } else publish(list(signature=signature,code=code,spec=as.list(a)),cfgpath)
  tryCatch({
    t0 <- proc.time()[3]
    m <- a$method
    input <- file.path(data,paste0(a$panel,".rds"))
    stopifnot(identical(sha(input),a$sha256))
    d <- readRDS(input)
    stopifnot(d$app==a$app,d$name==a$name)
    if(m%in%study_bayes){
      x <- bayes_job(d,a,folder)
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
    row$seconds <- as.numeric(proc.time()[3]-t0)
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
