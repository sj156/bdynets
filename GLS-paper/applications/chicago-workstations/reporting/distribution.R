# Integrate the complete posterior mixture before extracting quantiles, scores,
# and interval bounds. In particular, neither CRPS nor NLPD averages over chunks.
finish_marginal <- function(y,fine,coarse,tail,D) {
  K <- ncol(fine)
  stopifnot(max(y)<K,min(y)>=0)
  fine <- fine/D
  difference <- matrixStats::rowMaxs(abs(fine-coarse/D))
  F <- matrixStats::rowCumsums(fine)
  if(max(difference)>1e-8 || any(F[,K] <= .975) || max(F)>1+1e-10)
    stop("Marginal CDF failed the quadrature or 97.5% tail check")
  q <- function(prob)rowSums(F<prob)
  med <- q(.5); lo <- q(.025); hi <- q(.975)
  head_crps <- rowSums((F-outer(y,0:(K-1L),"<="))^2)
  # Remaining sum of squared survival probabilities for k>=K is between
  # zero and Pr(X>K)*E[(X-K)+]. For Lambda<=K/2 use Poisson domination.
  # For larger rates, accumulate their probability and first moment exactly
  # under each lognormal law. This avoids a draws-by-draws tail matrix.
  c <- K/2
  cap_prob <- tail[,1]/D + ppois(K,c,lower.tail=FALSE)
  cap_first <- tail[,2]/D + c*ppois(K-1L,c,lower.tail=FALSE)
  gap <- cap_prob*cap_first
  log_score <- -log(fine[cbind(seq_along(y),y+1L)])
  stopifnot(all(is.finite(gap)),all(gap>=0),all(is.finite(log_score)))
  data.frame(median=med,lower=lo,upper=hi,CRPS=head_crps+gap/2,
     NLPD=log_score,cover=lo<=y & y<=hi,
     IS95=hi-lo+40*(pmax(0,lo-y)+pmax(0,y-hi)),
     quad_error=difference,crps_gap=gap)
}
# Submitted count regressions give plug-in marginals only. Do not manufacture
# dependency assumptions for network totals or distributions for point models.
count_marginal <- function(y,mu) {
  stopifnot(length(y)==length(mu),all(is.finite(mu)),min(mu)>=0)
  if(max(mu)>1e8) return(NULL)
  lo <- qpois(.025,mu); hi <- qpois(.975,mu)
  cr <- (y-mu)*(2*ppois(y,mu)-1)+2*mu*dpois(y,mu)-
    mu*(besselI(2*mu,0,TRUE)+besselI(2*mu,1,TRUE))
  data.frame(median=qpois(.5,mu),lower=lo,upper=hi,CRPS=cr,
             NLPD=-dpois(y,mu,log=TRUE),cover=lo<=y & y<=hi,
             IS95=hi-lo+40*(pmax(0,lo-y)+pmax(0,y-hi)))
}

# Read one balanced chunk, update scalar and probability summaries in place,
# then drop all references to the forecast arrays before opening the next one.
score_chunk <- function(i,p,index,folder,chain,valid,group,fine,coarse,means,maxima,tail,cores) {
  at <- index[[i]]
  chunk <- if(length(p$chunks))readRDS(file.path(folder,p$chunks[i])) else p
  shape <- c(dim(p$mean),length(at))
  u <- chunk$rate_moments
  stopifnot(identical(chunk$draws,p$draws[at]),identical(chunk$label,p$label),
     identical(chunk$rows,p$rows),is.null(chunk$nb_size),
     identical(dim(chunk$y),shape),identical(dim(chunk$lambda),shape),
     identical(dim(u$variance),shape),identical(dim(u$location),shape),
     all(is.finite(u$location)),all(is.finite(u$variance)),min(u$variance)>=0,
     all(is.finite(chunk$lambda)),min(chunk$lambda)>=0,
     all(is.finite(chunk$y)),min(chunk$y)>=0,all(chunk$y==floor(chunk$y)))
  if(!is.null(dimnames(chunk$y)[[2L]]))
    stopifnot(identical(dimnames(chunk$y)[[2L]],colnames(p$mean)))
  add_probabilities(u$location,u$variance,valid,chain[at],length(p$mean),
                    fine,coarse,means,maxima,tail,cores)
  group$add(chunk$y,i)
  max(u$variance)
}

chicago_scores <- function(d,x,folder,cores=1L) {
  p <- x$prediction
  cfg <- x$metadata$control
  n <- (cfg$n_iter-cfg$burn_mcmc)%/%cfg$thin
  D <- length(p$draws)
  ch <- as.integer(cfg$n_chains)
  grp <- as.integer((p$draws-1L)%/%n+1L)
  rr <- p$rate_moments
  valid <- which(d$mask)
  y <- d$Y[d$te,,drop=FALSE][valid]
  stopifnot(ch%in%c(study_budget("smoke")$chains,study_budget("full")$chains),all(tabulate(grp,nbins=ch)==D/ch),all(grp%in%seq_len(ch)),
    identical(p$draws,x$metadata$draws),identical(x$mu,p$mean),identical(p$label,cfg$matched),
    cfg$likelihood=="poisson",cfg$work_prior=="adaptive",cfg$expanded,
    isTRUE(all.equal(cfg$projected_scale,log(2)/qnorm(.975))),
    cfg$graph_ar==0,cfg$level_ar==0,
    identical(dim(rr$chain_mean),c(dim(d$mask),ch)),identical(dim(rr$max_share),dim(d$mask)))
  streamed <- length(p$chunks)>0L
  if(streamed)stopifnot(is.null(p$y),is.null(p$lambda),is.null(rr$location),is.null(rr$variance),
                        length(p$chunk_draws)==length(p$chunks))
  index <- if(streamed)lapply(p$chunk_draws,match,table=p$draws) else list(seq_len(D))
  for(at in index) {
    sizes <- tabulate(grp[at],nbins=ch)
    stopifnot(!anyNA(at),min(sizes)>0,max(sizes)==min(sizes),
              max(sizes)<=if(streamed)20L else 200L)
  }
  scratch <- tempfile("chicago-permutations-")
  stopifnot(dir.create(scratch))
  on.exit(unlink(scratch,recursive=TRUE))
  group <- group_stream(d,p,index,scratch,cores)
  nc <- length(valid)
  # Separate arrays because the C++ update routine writes to each in place.
  fine <- matrix(0,nc,128L)
  coarse <- matrix(0,nc,128L)
  means <- matrix(0,nc,ch)
  maxima <- numeric(nc)
  tail <- matrix(0,nc,2L)
  vmax <- 0
  for(i in seq_along(index)) {
    if(streamed)message("  Scoring forecast chunk ",i," of ",length(index))
    vmax <- max(vmax,score_chunk(i,p,index,folder,grp,valid,group,fine,coarse,means,maxima,tail,cores))
    if(streamed)gc(verbose=FALSE)
  }
  if(streamed)stopifnot(identical(vmax,rr$max_variance))
  summed <- rowSums(means)
  chain <- matrix(rr$chain_mean,ncol=ch)[valid,,drop=FALSE]
  stopifnot(all(is.finite(summed)),min(summed)>0,
            max(abs(maxima/summed-rr$max_share[valid]))<1e-8,
            max(abs(summed/D/x$mu[valid]-1))<1e-8,
            max(abs(means/(D/ch)/chain-1))<1e-8)
  point <- finish_marginal(y,fine,coarse,tail,D)
  by_chain <- do.call(rbind,lapply(seq_len(ch),function(i) {
    scores <- mean_scores(d,rr$chain_mean[,,i])
    data.frame(chain=i,bias=scores[["bias"]],RMSE=scores[["RMSE"]])
  }))
  r <- range(by_chain$RMSE)
  spread <- diff(r)/max(mean_scores(d,p$mean)[["RMSE"]],.Machine$double.eps)
  stability <- data.frame(peak_share=max(rr$max_share[valid]),
     log_variance=vmax,max_mean=max(p$mean[valid]),chain_min=r[1],chain_max=r[2],
     relative_spread=spread,quad_error=max(point$quad_error),crps_width=max(point$crps_gap),
     forecast_chunks=length(index),max_chunk_per_chain=max(lengths(index))%/%ch)
  g <- group$finish()
  totals <- subset(g$origins,replicate==0L & group=="network")
  stopifnot(all(totals$time==d$time[d$te]),
     max(abs(totals$mean-rowSums(p$mean*d$mask)))<1e-8,
     all(totals$observed==rowSums(d$Y[d$te,,drop=FALSE]*d$mask)))
  list(point=point,stability=stability,chains=by_chain,groups=g,totals=totals)
}
