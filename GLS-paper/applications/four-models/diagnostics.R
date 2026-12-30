# Exact rank diagnostics require a scalar trace over all draws. Transpose
# only one <=100-row checkpoint at a time to small groups on local disk.
# Each stored group is a sequence of column-major matrices, one per input
# checkpoint, in chain order. Read one scalar column at a time from a group.
# Never materialize a chain of coefficient, loading, path, or calendar draws.
.study_scalar_fields <- function(f) {
  # Mirror gls_diagnostics() in 0.3.0.9022 for the two matched families.
  # Examine the conditional discount odds separately from sampled grid values.
  cfg <- f$control
  fields <- c("tau","tau_own","chi","tau0","intercept",
              if(cfg$matched=="RE-GLS")c("common_rms","state_rms"),
              "network_rms","slope_rms","varying_rms","mean_fraction",
              "discount",if(cfg$likelihood=="nb")"nb_size",
              if(!is.null(f$history))"history_slope",
              if(isTRUE(cfg$dynamic_shrinkage))c("loading_scale","innovation_ratio"),
              if(cfg$matched=="RE-GLS")c("sigma","omega"),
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
              ncol(u$beta)==length(f$train_rows)+1L,all(idx%in%seq_len(ncol(u$b))),
              ncol(u$ell)==length(idx),all(fields%in%colnames(u$pars)))
    if(cf$likelihood=="nb")stopifnot(all(u$pars[,"nb_size"]>0))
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
  stopifnot(last==z$n_saved)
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
        dimnames(counts) <- list(discount=as.character(grid),chain=seq_len(ncol(x)))
        switches <- apply(x,2,function(v)sum(diff(v)!=0))
        stopifnot(all(colSums(counts)==nrow(x)))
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
  list(diagnostics=do.call(rbind,rows),discount_splits=cuts,counts=counts,
       switches=switches,odds=odds)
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
  stopifnot(!is.null(f$draw_store),ch==cf$n_chains,ch>=2L,n>=8L,
            cf$likelihood%in%c("poisson","nb"),length(cf$discount_grid)>=2L,
            is.null(cf$re_ar),!isTRUE(cf$common_shrinkage),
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
