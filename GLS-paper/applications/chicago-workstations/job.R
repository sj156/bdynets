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
bayes_job <- function(d,a,folder) {
  seed <- a$seed; m <- a$method
  N <- a$iterations
  thin <- a$thin
  cfg <- bdynets::gls_adaptive_control(n_iter=N,burn_mcmc=a$warmup,thin=thin,n_chains=a$chains,
         expanded=TRUE,likelihood="poisson",seed=seed,graph_weighting=TRUE,
         projected_scale=log(2)/qnorm(.975),discount_grid=c(.90,.95,.98,.995),
         graph_ar=0,level_ar=0,
         matched=if(m=="gls") "GLS" else "RE-GLS",
         work_prior="adaptive",progress_every=min(N,800L))
  store <- file.path(folder,"chainstore")
  workers <- min(a$chains,cores)
  if(profile=="full" && (workers!=10L || bdynets:::.agls_worker_count(10L,10L)!=10L))
    stop("Ten available workers are required for a full Bayesian job. Check CPU and scheduler limits.")
  pp <- d$pairs
  f <- bdynets::gls_fit_adaptive(d$Y,d$graph,d$Q,d$tr,control=cfg,max_workers=workers,
       pairs=pp,lag_counts=d$lag_counts,history=d$history,checkpoint_dir=store,
       checkpoint_every=a$checkpoint,resume=file.exists(file.path(store,"run.rds")))
  publish(f,file.path(folder,"fit.rds"))
  if(profile=="full"){
    pids <- vapply(f$chains,"[[",0,"worker_pid")
    stopifnot(f$max_workers==10L,length(unique(pids))==10L)
  }
  detail <- check_matched_draws(f,folder,workers)
  dg <- detail$diagnostics
  detail$diagnostics <- NULL
  ids <- study_forecast_ids(a)
  p <- if(profile=="full")predict_study(f,d,ids,seed+20000L,workers,folder) else
    predict(f,rows=d$te,draws=ids,seed=seed+20000L,max_workers=workers,rate_moments=TRUE)
  stopifnot(identical(as.integer(p$draws),ids))
  # Check the integrated means before any score that might be insensitive to tails.
  u <- p$rate_moments
  if(length(p$chunks))stopifnot(is.finite(u$max_variance),u$max_variance>=0) else
    stopifnot(all(is.finite(u$variance)),all(u$variance>=0),all(is.finite(u$location)))
  stopifnot(all(is.finite(p$mean)),all(p$mean>0),all(is.finite(u$max_share)),
            max(abs(apply(u$chain_mean,c(1,2),mean)/p$mean-1))<1e-8)
  chain_scores <- t(vapply(seq_len(a$chains),function(j)mean_scores(d,u$chain_mean[,,j])[c("RMSE","bias")],
                           c(RMSE=0,bias=0)))
  detail$forecast_by_chain <- chain_scores
  detail$peak_share <- max(u$max_share[d$mask])
  detail$max_log_variance <- if(length(p$chunks))u$max_variance else max(u$variance)
  detail$spread <- diff(range(chain_scores[,"RMSE"]))/max(1e-12,mean_scores(d,p$mean)[["RMSE"]])
  dp <- if(!length(p$chunks))posterior_scores(d,p)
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

# Exact rank diagnostics require a scalar trace over all draws. Transpose
# only one <=100-row checkpoint at a time to small groups on local disk.
# Each stored group is a sequence of column-major matrices, one per input
# checkpoint, in chain order. Read one scalar column at a time from a group.
# Never materialize a chain of coefficient, loading, path, or calendar draws.
.study_scalar_fields <- function(f) {
  # Same parameter order as the matched Poisson branch in bdynets 9017.
  fields <- c("tau","tau_own","chi","tau0","intercept",
              if(f$control$matched=="RE-GLS")c("common_rms","state_rms"),
              "network_rms","slope_rms","varying_rms","mean_fraction",
              "discount","history_slope",
              if(f$control$matched=="RE-GLS")c("sigma","omega"),
              "discount_log_odds")
  if(!any(f$graph$own))fields <- setdiff(fields,"tau_own")
  if(all(f$graph$own))fields <- setdiff(fields,"tau")
  if(f$graph$delta==0)fields <- setdiff(fields,"chi")
  fields
}

.study_map <- function(ids,cores,task) {
  if(!length(ids))return(list())
  out <- parallel::mclapply(ids,task,mc.cores=min(cores,length(ids)),mc.set.seed=FALSE,
                            mc.allow.recursive=FALSE)
  failed <- vapply(out,function(x)is.null(x)||inherits(x,"try-error"),TRUE)
  if(any(failed))stop("Diagnostic worker failed for ",paste(ids[failed],collapse=", "),
                      ". ",as.character(out[[which(failed)[1L]]]))
  out
}

.study_write_trace_groups <- function(f,j,fields,groups,paths) {
  streams <- list()
  on.exit(for(con in streams)close(con))
  for(i in which(nzchar(paths)))streams[[as.character(i)]] <- file(paths[i],"wb")
  cf <- f$control
  idx <- f$layout$terms
  chain <- f$chains[[j]]
  z <- chain$draw_chunks
  stopifnot(chain$chain_id==j,length(z$files)==length(z$sizes),length(z$hashes)==length(z$sizes))
  last <- 0L
  for(k in seq_along(z$files)) {
    size <- z$sizes[k]
    path <- file.path(f$draw_store$path,z$files[k])
    if(!identical(unname(tools::md5sum(path)),z$hashes[k]))stop("Checksum mismatch in ",path)
    rec <- readRDS(path)
    stopifnot(rec$chain_id==j,rec$first_draw==last+1L,rec$last_draw==last+size,
              rec$iteration==cf$burn_mcmc+(last+size)*cf$thin)
    last <- last+size
    u <- rec$draws
    stopifnot(nrow(u$b)==size,nrow(u$ell)==size,nrow(u$beta)==size,nrow(u$pars)==size,
              ncol(u$ell)==length(idx),all(fields%in%colnames(u$pars)))
    if(nzchar(paths[1L]))writeBin(as.double(u$pars[,fields,drop=FALSE]),streams[["1"]])
    beta <- u$beta[,-1L,drop=FALSE]
    loc <- rowMeans(beta)
    amp <- matrixStats::rowSds(beta)
    for(i in which(nzchar(paths[-1L]))) {
      g <- groups[[i]]
      el <- u$ell[,g,drop=FALSE]
      con <- streams[[as.character(i+1L)]]
      writeBin(as.double(u$b[,idx[g],drop=FALSE]+el*loc),con)
      writeBin(as.double(abs(el)*amp),con)
      rm(el)
    }
    rm(beta,u,rec)
  }
  TRUE
}

.study_trace_reader <- function(path,width,sizes,n,ch,callback) {
  streams <- list()
  on.exit(for(con in streams)close(con))
  stopifnot(length(path)==ch,all(file.size(path)==8*width*n))
  for(j in seq_len(ch))streams[[j]] <- file(path[j],"rb")
  offset <- c(0L,head(cumsum(sizes),-1L))
  chains <- offset%/%n+1L
  starts <- offset%%n
  get <- function(column) {
    stopifnot(column>=1L,column<=width)
    x <- numeric(n*ch)
    pos <- starts*(8*width)+(column-1L)*(8*sizes)
    for(i in seq_along(sizes)){
      con <- streams[[chains[i]]]
      seek(con,pos[i],origin="start")
      a <- readBin(con,"double",n=sizes[i])
      if(length(a)!=sizes[i])stop("Truncated diagnostic scratch file ",path[chains[i]])
      x[offset[i]+seq_len(sizes[i])] <- a
    }
    dim(x) <- c(n,ch)
    stopifnot(all(is.finite(x)))
    x
  }
  callback(get)
}

.study_diagnostic <- function(x) {
  c(Rhat=posterior::rhat(x),bulk=posterior::ess_bulk(x),tail=posterior::ess_tail(x))
}

.study_scalar_checks <- function(get,fields,grid) {
  rows <- list()
  for(i in seq_along(fields)) {
    key <- fields[i]
    x <- get(i)
    if(key=="discount_log_odds"){
      odds <- .study_diagnostic(x)
    } else {
      valid <- ncol(x)>=2L && nrow(x)>=8L && all(apply(x,2L,sd)>0)
      values <- if(valid).study_diagnostic(x) else rep(NA_real_,3L)
      rows[[i]] <- data.frame(parameter=key,mean=mean(x),sd=sd(c(x)),Rhat=unname(values[1L]),
                              ESS_bulk=unname(values[2L]),ESS_tail=unname(values[3L]))
      if(key=="discount") {
        stopifnot(all(x%in%grid))
        counts <- apply(x,2,function(v)tabulate(match(v,grid),nbins=length(grid)))
        cuts <- do.call(rbind,lapply(head(grid,-1L),function(g) {
          y <- 1*(x<=g)
          changes <- apply(y,2,function(v)sum(diff(v)!=0))
          data.frame(leq=g,proportion=mean(y),minimum_switches=min(changes),
                     Rhat=if(sd(c(y))>0)posterior::rhat_basic(y) else NA_real_,
                     ESS=if(sd(c(y))>0)posterior::ess_basic(y) else NA_real_)
        }))
      }
    }
    rm(x)
  }
  list(diagnostics=do.call(rbind,rows),discount_splits=cuts,counts=counts,odds=odds)
}

.study_lag_checks <- function(get,g) {
  order <- as.integer(rbind(seq_along(g),seq_along(g)+length(g)))
  z <- t(vapply(order,function(i).study_diagnostic(get(i)),c(Rhat=0,bulk=0,tail=0)))
  data.frame(term=rep(g,each=2L),kind=rep(c("average","variation"),length(g)),z)
}

check_matched_draws <- function(f,folder,workers) {
  cf <- f$control
  n <- (cf$n_iter-cf$burn_mcmc)%/%cf$thin
  ch <- length(f$chains)
  stopifnot(!is.null(f$draw_store),ch==cf$n_chains,cf$likelihood=="poisson",
            cf$work_prior=="adaptive",cf$matched%in%c("GLS","RE-GLS"))
  sizes <- unlist(lapply(f$chains,function(h){
    x <- h$draw_chunks
    stopifnot(x$n_saved==n,sum(x$sizes)==n,all(x$sizes>0L),all(x$sizes<=100L))
    x$sizes
  }),use.names=FALSE)
  fields <- .study_scalar_fields(f)
  ids <- seq_along(f$layout$terms)
  groups <- unname(split(ids,(ids-1L)%/%128L))
  widths <- c(length(fields),2L*lengths(groups))
  # Reuse completed groups after interruption only for the same chains.
  cache <- file.path(folder,"diagnostics")
  dir.create(cache,showWarnings=FALSE)
  key <- digest::digest(list(cf,fields,groups,f$layout$terms,lapply(f$chains,"[[","draw_chunks")),
                        algo="sha256",serializeVersion=2L)
  files <- file.path(cache,sprintf("summary-%03d.rds",seq_along(widths)))
  done <- file.exists(files)
  paths <- vapply(seq_len(ch),function(j) {
    p <- file.path(cache,sprintf("scratch-chain-%02d-group-%03d.bin",j,seq_along(widths)))
    p[done] <- ""
    p
  },character(length(widths)))
  on.exit(unlink(paths[nzchar(paths)]))
  if(any(!done)){
    message("Preparing diagnostic traces from ",length(sizes)," checkpoints on ",workers," workers")
    .study_map(seq_len(ch),workers,function(j)
      .study_write_trace_groups(f,j,fields,groups,paths[,j]))
  }
  # Each worker now evaluates a single scalar quantity at a time across
  # all chains. Only small summaries are returned to the parent process.
  summary <- .study_map(seq_along(widths),workers,function(i){
    if(done[i]){
      saved <- readRDS(files[i])
      stopifnot(saved$index==i,identical(saved$key,key),
                identical(saved$hash,digest::digest(saved$data,algo="sha256",serializeVersion=2L)))
      saved$data
    } else {
      message("Diagnostic group ",i," of ",length(widths))
      data <- .study_trace_reader(paths[i,],widths[i],sizes,n,ch,function(get) {
        if(i==1L).study_scalar_checks(get,fields,sort(cf$discount_grid)) else
          .study_lag_checks(get,groups[[i-1L]])
      })
      h <- digest::digest(data,algo="sha256",serializeVersion=2L)
      publish(list(key=key,index=i,data=data,hash=h),files[i])
      unlink(paths[i,])
      data
    }
  })
  out <- summary[[1L]]
  out$terms <- do.call(rbind,summary[-1L])
  out$starts <- lapply(f$chains,"[[","initial_summary")
  out$chunk_sizes <- sizes
  out
}
