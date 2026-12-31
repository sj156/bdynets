# Exact rank diagnostics require a scalar trace over all draws. Transpose
# only one <=100-row checkpoint at a time to small groups on local disk.
# Each stored group is a sequence of column-major matrices, one per input
# checkpoint, in chain order. Read at most 32 adjacent columns at once.
# Never materialize a chain of coefficient, loading, path, or calendar draws.
.study_scalar_fields <- function(f) {
  # Mirror gls_diagnostics() for the two matched families.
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

.study_write_trace_groups <- function(f,j,fields,groups,paths,selected=NULL) {
  streams <- list()
  on.exit(for(con in streams)close(con))
  for(i in which(nzchar(paths)))streams[[as.character(i)]] <- file(paths[i],"wb")
  cf <- f$control
  idx <- f$layout$terms
  chain <- f$chains[[j]]
  z <- chain$draw_chunks
  stopifnot(chain$chain_id==j,length(z$files)==length(z$sizes),length(z$hashes)==length(z$sizes))
  last <- 0L
  nb <- rep(NA_real_,length(selected))
  lag_paths <- which(nzchar(paths[-1L]))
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
    if(cf$likelihood=="nb"){
      sizes <- u$pars[,"nb_size"]
      stopifnot(all(is.finite(sizes)),all(sizes>0))
      if(length(selected)){
        pos <- which(selected>=rec$first_draw & selected<=last)
        nb[pos] <- sizes[selected[pos]-rec$first_draw+1L]
      }
    }
    if(nzchar(paths[1L]))writeBin(as.double(u$pars[,fields,drop=FALSE]),streams[["1"]])
    if(!length(lag_paths)){
      rm(u,rec)
      next
    }
    beta <- u$beta[,-1L,drop=FALSE]
    loc <- rowMeans(beta)
    amp <- matrixStats::rowSds(beta)
    for(i in lag_paths) {
      g <- groups[[i]]
      el <- u$ell[,g,drop=FALSE]
      con <- streams[[as.character(i+1L)]]
      writeBin(as.double(u$b[,idx[g],drop=FALSE]+el*loc),con)
      writeBin(as.double(abs(el)*amp),con)
      rm(el)
    }
    rm(beta,u,rec)
  }
  stopifnot(last==z$n_saved,all(is.finite(nb)))
  if(is.null(selected))TRUE else nb
}

# The index comes from the verified checkpoints, independently of predict().
# Keep the draw schedule and ordered chain metadata in its checksum so a
# restart can validate the index without decompressing checkpoints again.
.study_nb_hash <- function(f,ids,size) {
  chains <- lapply(f$chains,function(x)list(x$chain_id,x$draw_chunks))
  digest::digest(list("nb-index-v1",f$control,chains,ids,size),
                 algo="sha256",serializeVersion=2L)
}

.study_nb_lookup <- function(f,folder,ids) {
  p <- file.path(folder,"diagnostics","nb-index.rds")
  index <- readRDS(p)
  if(!identical(index$hash,.study_nb_hash(f,index$ids,index$size)) ||
     length(index$size)!=length(index$ids) || any(!is.finite(index$size)) ||
     any(index$size<=0) || is.unsorted(index$ids,strictly=TRUE))
    stop("Mismatched or damaged negative-binomial size index ",p)
  # With the original three-argument diagnostics call all draws are indexed.
  pos <- match(ids,index$ids)
  if(anyNA(pos))stop("Forecast draws missing from negative-binomial size index ",p)
  index$size[pos]
}

.study_trace_reader <- function(path,width,sizes,n,ch,callback) {
  streams <- list()
  on.exit(for(con in streams)close(con))
  stopifnot(length(path)==ch,all(file.size(path)==8*width*n))
  for(j in seq_len(ch))streams[[j]] <- file(path[j],"rb")
  offset <- c(0L,head(cumsum(sizes),-1L))
  chains <- offset%/%n+1L
  starts <- offset%%n
  # A regular batch holds <= 51.2 MB at 10 x 20,000 draws. Keep the
  # scalar read path for irregular checkpoints (including a short tail).
  batch <- if(all(sizes==sizes[1L]))min(width,32L) else 1L
  load <- function(first) {
    count <- min(batch,width-first+1L)
    x <- matrix(NA_real_,n*ch,count)
    pos <- starts*(8*width)+(first-1L)*(8*sizes)
    for(i in seq_along(sizes)){
      con <- streams[[chains[i]]]
      seek(con,pos[i],origin="start")
      total <- sizes[i]*count
      a <- readBin(con,"double",n=total)
      if(length(a)!=total)stop("Truncated diagnostic scratch file ",path[chains[i]])
      x[offset[i]+seq_len(sizes[i]),] <- a
    }
    x
  }
  first <- 0L
  buffer <- NULL
  get <- function(column) {
    stopifnot(column>=1L,column<=width)
    if(is.null(buffer) || column<first || column>=first+ncol(buffer)){
      first <<- column
      buffer <<- load(first)
    }
    x <- buffer[,column-first+1L]
    dim(x) <- c(n,ch)
    stopifnot(all(is.finite(x)))
    x
  }
  callback(get)
}

# With an even draw count splitting only reshapes the draws. Rank once
# before the split, preserving posterior's folded R-hat and tail ESS.
# Odd chains discard the middle observation during the split. Use the
# reference calls there and for unverified versions of posterior.
.study_diagnostic <- local({
  supported <- NULL
  function(x) {
    if(is.null(supported))supported <<- utils::packageVersion("posterior")=="1.7.0"
    if(!supported || nrow(x)%%2L || !all(is.finite(x)))
      return(c(Rhat=posterior::rhat(x),bulk=posterior::ess_bulk(x),tail=posterior::ess_tail(x)))
    z <- posterior::z_scale(x)
    folded <- posterior::z_scale(abs(x-stats::median(x)))
    c(Rhat=max(posterior::rhat_basic(z),posterior::rhat_basic(folded)),
      bulk=posterior::ess_basic(z),tail=posterior::ess_tail(x))
  }
})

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
  # Read averages then variations in file order, interleave in the report.
  z <- t(vapply(seq_along(order),function(i).study_diagnostic(get(i)),c(Rhat=0,bulk=0,tail=0)))
  z <- z[order,,drop=FALSE]
  data.frame(term=rep(g,each=2L),kind=rep(c("average","variation"),length(g)),z)
}

check_matched_draws <- function(f,folder,workers,draw_ids=NULL,version=NULL) {
  if(is.null(version) && exists("root") && file.exists(file.path(root,"diagnostics.R")))
    version <- unname(tools::md5sum(file.path(root,"diagnostics.R")))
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
  # Preserve the number of files but spread a short final group evenly.
  groups <- unname(split(ids,floor((ids-1)*ceiling(length(ids)/128)/length(ids))))
  widths <- c(length(fields),2L*lengths(groups))
  # Reuse completed groups after interruption only for the same chains.
  cache <- file.path(folder,"diagnostics")
  dir.create(cache,showWarnings=FALSE)
  key <- digest::digest(list(version,as.character(utils::packageVersion("posterior")),
                             cf,fields,groups,f$layout$terms,lapply(f$chains,"[[","draw_chunks")),
                        algo="sha256",serializeVersion=2L)
  files <- file.path(cache,sprintf("summary-%03d.rds",seq_along(widths)))
  done <- file.exists(files)
  paths <- vapply(seq_len(ch),function(j) {
    p <- file.path(cache,sprintf("scratch-chain-%02d-group-%03d.bin",j,seq_along(widths)))
    p[done] <- ""
    p
  },character(length(widths)))
  on.exit(unlink(paths[nzchar(paths)]))
  build_index <- FALSE
  if(cf$likelihood=="nb"){
    if(is.null(draw_ids))draw_ids <- seq_len(n*ch)
    stopifnot(length(draw_ids)>0L,all(is.finite(draw_ids)),all(draw_ids==floor(draw_ids)),
              all(draw_ids>=1L & draw_ids<=n*ch),!is.unsorted(draw_ids,strictly=TRUE))
    draw_ids <- as.integer(draw_ids)
    index_path <- file.path(cache,"nb-index.rds")
    build_index <- !file.exists(index_path)
    if(!build_index).study_nb_lookup(f,folder,draw_ids)
  }
  if(any(!done)||build_index){
    message("Preparing diagnostic traces from ",length(sizes)," checkpoints on ",workers," workers")
    values <- .study_map(seq_len(ch),workers,function(j){
      selected <- if(build_index)draw_ids[draw_ids>(j-1L)*n & draw_ids<=j*n]-(j-1L)*n
      .study_write_trace_groups(f,j,fields,groups,paths[,j],selected)
    })
    if(build_index){
      nb <- unlist(values,use.names=FALSE)
      stopifnot(length(nb)==length(draw_ids),all(is.finite(nb)),all(nb>0))
      publish(list(ids=draw_ids,size=nb,hash=.study_nb_hash(f,draw_ids,nb)),index_path)
    }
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
