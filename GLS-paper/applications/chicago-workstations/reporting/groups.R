# Global permutations, even when each chunk contains several chains. Store
# destinations, not predictions. At 16,000 draws and 552 sites the transient
# two-byte index files together occupy about 353 MB, shared across months.
prepare_shuffles <- function(index,D,k,nrep,seed,scratch) {
  stopifnot(D<=32767L,identical(sort(unlist(index,use.names=FALSE)),seq_len(D)))
  paths <- file.path(scratch,paste0("perm-",seq_along(index)))
  kind <- RNGkind()
  exists_seed <- exists(".Random.seed",env=.GlobalEnv,inherits=FALSE)
  if(exists_seed) state <- get(".Random.seed",env=.GlobalEnv)
  on.exit({
    do.call(RNGkind,as.list(kind))
    if(exists_seed) assign(".Random.seed",state,envir=.GlobalEnv)
    else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))
      rm(".Random.seed",envir=.GlobalEnv)
  })
  set.seed(seed,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  # Permutation order matches the original in-memory procedure exactly.
  # For y[,perm], the original draw i contributes at inverse_perm[i].
  slots <- seq_len(D)
  batch <- max(1L,as.integer(1e6%/%D))
  for(first in seq.int(1L,k*nrep,by=batch)) {
    count <- min(batch,k*nrep-first+1L)
    inv <- vapply(seq_len(count),function(j) {
      out <- integer(D)
      out[sample.int(D)] <- slots
      out
    },integer(D))
    for(i in seq_along(paths)) {
      f <- file(paths[i],"ab")
      tryCatch(writeBin(as.integer(inv[index[[i]],]),f,size=2L),finally=close(f))
    }
  }
  stopifnot(all(file.size(paths)==2*lengths(index)*k*nrep))
  paths
}

group_stream <- function(d,p,index,scratch,cores) {
  n <- length(d$te)
  k <- ncol(d$Y)
  D <- length(p$draws)
  obs <- d$Y[d$te,,drop=FALSE]
  ok <- d$mask
  sites <- colnames(d$Y)
  stopifnot(n>0L,k>1L,length(d$tr)>0L,max(d$tr)<min(d$te),
            !is.unsorted(d$te,strictly=TRUE),length(sites)==k,!anyDuplicated(sites),
            identical(p$rows,as.integer(d$te)),identical(dim(p$mean),dim(obs)),
            identical(colnames(p$mean),sites),D>=2L,
            !is.unsorted(p$draws,strictly=TRUE),all(is.finite(p$draws)),
            length(d$time)>=max(d$te),identical(dim(obs),dim(ok)),is.logical(ok),!anyNA(ok),
            all(is.finite(obs[ok])),all(is.finite(p$mean[ok])))
  if (!is.null(d$quality)) stopifnot(all(ok==d$quality[d$te,,drop=FALSE]))
  model <- as.character(p$label)
  mu <- colMeans(d$Y[d$tr,,drop=FALSE])
  stopifnot(all(is.finite(mu)))
  strata <- ifelse(mu>stats::median(mu),"high","low")
  site_info <- data.frame(site=sites,training_mean=mu,group=strata,valid=colSums(ok))
  which_sites <- list(network=seq_len(k),high=which(strata=="high"),low=which(strata=="low"))
  sum_valid <- function(y,j) {
    x <- y[,j,drop=FALSE]
    x[!ok[,j,drop=FALSE]] <- 0
    rowSums(x)
  }
  target <- lapply(names(which_sites),function(group){
    j <- which_sites[[group]]
    count <- rowSums(ok[,j,drop=FALSE])
    if(any(count<1L)) stop("No valid sites at some origins in ",group)
    data.frame(model,group,row=d$te,time=as.character(d$time[d$te]),n=count,
               observed=sum_valid(obs,j),mean=sum_valid(p$mean,j))
  })
  seed <- 9012001L
  nrep <- 20L
  paths <- prepare_shuffles(index,D,k,nrep,seed,scratch)
  # Only scalar group totals per month, draw and shuffle survive a chunk.
  totals <- array(0,c(n,D,nrep+1L,2L))
  add <- function(y,i){
    at <- index[[i]]
    N <- length(at)*k*nrep
    inv <- readBin(paths[i],integer(),n=N,size=2L)
    stopifnot(length(inv)==N,min(inv)>=1L,max(inv)<=D)
    add_group_totals(y,ok,strata=="high",at,inv,totals,D,nrep,cores)
  }
  once <- function(r) {
    hi <- totals[,,r+1L,1L]
    lo <- totals[,,r+1L,2L]
    sums <- list(hi+lo,hi,lo)
    do.call(rbind,lapply(seq_along(target),function(g){
      t <- target[[g]]
      s <- dist_scores(t$observed,sums[[g]])
      data.frame(t,replicate=r,draw_count=D,empirical_mean=rowMeans(sums[[g]]),
                 median=s$median,lower=s$lower,upper=s$upper,
                 CRPS=s$CRPS,coverage=s$cover,width=s$upper-s$lower,IS95=s$IS95,
                 median_MAE=abs(t$observed-s$median))
    }))
  }
  finish <- function() {
    origin <- do.call(rbind,lapply(0:nrep,once))
    mat <- function(key)matrix(origin[[key]],ncol=nrep+1L)
    stopifnot(all(mat("empirical_mean")==mat("empirical_mean")[,1L]))
    base <- origin[origin$replicate==0L,c("model","group","row","time","n","observed","mean")]
    metrics <- c("CRPS","coverage","width","IS95","median_MAE")
    paired <- do.call(rbind,lapply(metrics,function(metric){
      z <- mat(metric)
      joint <- z[,1L]
      shuffled <- rowMeans(z[,-1L,drop=FALSE])
      data.frame(base,metric,joint,shuffled,difference=joint-shuffled)
    }))
    summary <- do.call(rbind,lapply(metrics,function(metric){
      z <- mat(metric)
      do.call(rbind,lapply(names(which_sites),function(group){
        q <- colMeans(z[base$group==group,,drop=FALSE])
        shuffled <- mean(q[-1L])
        data.frame(model,group,metric,origins=n,draw_count=D,seed,repetitions=nrep,
                   joint=q[1L],shuffled,difference=q[1L]-shuffled,
                   shuffle_mcse=stats::sd(q[-1L])/sqrt(nrep))
      }))
    }))
    list(sites=site_info,origins=origin,paired=paired,summary=summary)
  }
  list(add=add,finish=finish)
}
