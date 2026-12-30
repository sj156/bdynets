# Shared by count and Bayesian methods. Mask before aggregation, even when
# an excluded observation is NA. Never sum across invalid receivers.
mean_scores <- function(d, mu) {
  y <- d$Y[d$te,,drop=FALSE]
  ok <- d$mask
  stopifnot(identical(dim(y),dim(mu)), all(is.finite(mu)), all(mu>=0),
            identical(dim(ok),dim(y)), is.logical(ok), !anyNA(ok), all(rowSums(ok)>0),
            all(is.finite(y[ok])), all(d$quality[d$te,,drop=FALSE]==ok))
  diff <- mu-y
  diff[!ok] <- 0
  e <- diff[ok]
  big <- max(abs(e))
  c(n=length(e),origins=nrow(y),MAE=mean(abs(e)),
    RMSE=if(big>0)big*sqrt(mean((e/big)^2)) else 0,
    bias=mean(e),total_MAE=mean(abs(rowSums(diff))))
}

# Cell medians and log probabilities use the whole mixture of conditional
# count distributions. Each column of rates uses the corresponding NB size.
mixture_cdf <- function(k, rates, size = NULL) {
  if (is.null(size)) {
    values <- ppois(k, rates)
  } else {
    values <- pnbinom(k, size = rep(size, each = nrow(rates)), mu = rates)
  }
  rowMeans(matrix(values, nrow(rates)))
}

mixture_logmass <- function(k, rates, size = NULL) {
  if (is.null(size)) {
    lp <- dpois(k, rates, log = TRUE)
  } else {
    lp <- dnbinom(k, size = rep(size, each = nrow(rates)), mu = rates, log = TRUE)
  }
  lp <- matrix(lp, nrow(rates))
  shift <- matrixStats::rowMaxs(lp)
  stopifnot(all(is.finite(shift)))
  shift + log(rowMeans(exp(lp - shift)))
}

# First count with CDF >= 1/2. The empirical median just starts the search.
# Markov's inequality bounds the median by ceil(2 E[Y]). A discrete Newton
# proposal speeds the search, with bisection fallback for very flat tails.
mixture_median <- function(rates, size, start) {
  stopifnot(nrow(rates) == length(start), is.null(size) || length(size) == ncol(rates))
  lower <- rep(-1, length(start))
  upper <- ceiling(2 * rowMeans(rates))
  k <- pmin(upper, start)
  active <- which(upper > 0)
  while (length(active)) {
    L <- rates[active, , drop = FALSE]
    at <- k[active]
    f <- mixture_cdf(at, L, size)
    p <- exp(mixture_logmass(at, L, size))
    prev <- f - p
    near <- which(abs(prev - .5) < 1e-9)
    if (length(near)) {
      prev[near] <- mixture_cdf(at[near] - 1, L[near, , drop = FALSE], size)
    }
    below <- f < .5
    above <- prev >= .5
    lower[active[below]] <- at[below]
    upper[active[above]] <- at[above] - 1
    again <- (below | above) & upper[active] > lower[active] + 1
    k[active[below | above]] <- upper[active[below | above]]
    active <- active[again]
    if (!length(active)) break
    prop <- at[again] + ceiling((.5 - f[again]) / p[again])
    lo <- lower[active]
    hi <- upper[active]
    bad <- !is.finite(prop) | prop <= lo | prop >= hi
    prop[bad] <- floor((lo[bad] + hi[bad]) / 2)
    k[active] <- prop
  }
  stopifnot(all(k >= 0), all(k == floor(k)))
  k
}

# Empirical 95% intervals and CRPS use synchronized predictive counts.
# For a sorted sample x, CRPS equals the sum of weighted |x_i-y| with
# weight (2i-1)/D^2 below y and (2D-2i+1)/D^2 above y. This form avoids
# subtracting two large nearly equal terms for very dispersed draws.
dist_scores <- function(y,v,lambda=NULL,size=NULL) {
  D <- ncol(v)
  stopifnot(D>=2L,nrow(v)==length(y),
            is.null(lambda)||identical(dim(lambda),dim(v)),
            is.null(size)||length(size)==D)
  weights <- (2*seq_len(D)-1)/as.double(D)^2
  reversed <- rev(weights)
  x <- vapply(seq_along(y),function(i) {
    z <- sort.int(v[i,],method="quick")
    delta <- z-y[i]
    crps <- sum(reversed*pmax(delta,0)-weights*pmin(delta,0))
    c(z[ceiling(c(.025,.5,.975)*D)],crps)
  },numeric(4L))
  lo <- x[1,]; med <- x[2,]; hi <- x[3,]
  logscore <- NA_real_
  if(!is.null(lambda)) {
    med <- mixture_median(lambda,size,med)
    logscore <- -mixture_logmass(y,lambda,size)
    stopifnot(all(is.finite(logscore)))
  }
  ans <- data.frame(median=med,lower=lo,upper=hi,CRPS=x[4,],
         cover=as.numeric(lo<=y & y<=hi),
         IS95=hi-lo+40*(pmax(0,y-hi)+pmax(0,lo-y)),NLPD=logscore)
  stopifnot(all(is.finite(as.matrix(ans[,1:6]))),all(ans$CRPS>=0))
  ans
}

# Transpose one forecast block at a time into job-local scratch. Each tile
# stores the selected cells of y and then lambda for each block, in that
# block's draw order. Totals are formed before leaving this synchronized
# block. Nothing below concatenates forecast arrays or MCMC states.
.score_append <- function(path,x,first) {
  con <- file(path,if(first)"wb" else "ab")
  on.exit(close(con))
  writeBin(as.double(x),con)
}

.score_transpose <- function(i,pr,folder,ok,cells,net,files) {
  path <- file.path(folder,pr$chunks[i])
  if(!file.exists(path)||!identical(.forecast_sha(path),pr$chunk_sha256[i]))
    stop("Missing or damaged forecast block ",path)
  z <- readRDS(path)
  ids <- pr$chunk_draws[[i]]
  B <- length(ids)
  shape <- c(dim(ok),B)
  stopifnot(identical(z$draws,ids),identical(z$rows,pr$rows),
            identical(z$label,pr$label),identical(dim(z$lambda),shape),
            identical(dim(z$y),shape),all(is.finite(z$y)),all(z$y>=0),
            all(z$y==floor(z$y)),all(is.finite(z$lambda)),all(z$lambda>=0))
  size <- z[["nb_size"]]
  if(pr$likelihood=="nb")
    stopifnot(is.numeric(size),length(size)==B,all(is.finite(size)),all(size>0))
  else stopifnot(is.null(size))
  offsets <- (seq_len(B)-1L)*length(ok)
  for(k in seq_along(cells)) {
    idx <- c(outer(cells[[k]],offsets,"+"))
    .score_append(files[k],c(z$y[idx],z$lambda[idx]),i==1L)
  }
  totals <- matrix(0,nrow(ok),B)
  for(j in seq_len(B))
    totals[,j] <- rowSums(matrix(z$y[,,j],nrow(ok))*ok)
  for(k in seq_along(net))
    .score_append(files[length(cells)+k],totals[net[[k]],,drop=FALSE],i==1L)
  size
}

posterior_scores <- function(d,pr,folder,workers) {
  stopifnot(length(workers)==1L,workers>=1L,dir.exists(folder),
            length(pr$likelihood)==1L,pr$likelihood%in%c("poisson","nb"),
            length(pr$chunks)>0L,identical(pr$chunks,.forecast_names(seq_along(pr$chunks))),
            length(pr$chunks)==length(pr$chunk_draws),length(pr$chunks)==length(pr$chunk_sha256),
            identical(pr$rows,as.integer(d$te)),!is.unsorted(pr$draws,strictly=TRUE),
            identical(sort(unlist(pr$chunk_draws,use.names=FALSE)),pr$draws))
  mean_scores(d,pr$mean)
  ok <- d$mask
  obs <- d$Y[d$te,,drop=FALSE]
  obs[!ok] <- 0
  truth <- rowSums(obs)
  D <- length(pr$draws)
  B <- lengths(pr$chunk_draws)
  stopifnot(D>=2L,all(B>0L),all(B<=200L))
  # One worker reads at most 32 scalar forecast traces and their rates.
  # Scratch uses 8 * D * (2 * number of valid cells + origins) bytes.
  tile <- function(rows)unname(split(rows,(seq_along(rows)-1L)%/%32L))
  cells <- tile(which(ok))
  net <- tile(seq_len(nrow(ok)))
  groups <- c(cells,net)
  ids <- seq_along(groups)
  # The launcher holds the job lock. "wb" resets these specific scratch
  # files on restart, including after an interrupted scoring pass.
  files <- file.path(folder,sprintf(".score-scratch-%05d.bin",ids))
  on.exit(unlink(files))
  message("Scoring ",D," forecasts across ",length(B)," blocks")
  sizes <- vector("list",length(B))
  for(i in seq_along(B)) {
    sizes[i] <- list(.score_transpose(i,pr,folder,ok,cells,net,files))
    gc(verbose=FALSE)
  }
  size <- unlist(sizes,use.names=FALSE)
  stopifnot(if(pr$likelihood=="nb")length(size)==D else is.null(size))
  # Within each tile, counts and rates alternate by block, and size follows
  # this same block order, even when the chain-major draw IDs interleave.
  counts <- rep(c(TRUE,FALSE),length(B))
  counts <- rep(counts,rep(B,each=2L))
  expected <- as.double(lengths(groups))*D*(1L+(ids<=length(cells)))
  stopifnot(all(file.size(files)==8*expected))
  score <- function(k) {
    index <- groups[[k]]
    raw <- readBin(files[k],"double",n=expected[k])
    stopifnot(length(raw)==expected[k])
    dim(raw) <- c(length(index),length(raw)%/%length(index))
    if(k>length(cells))dist_scores(truth[index],raw) else
      dist_scores(obs[index],raw[,counts,drop=FALSE],raw[,!counts,drop=FALSE],size)
  }
  message("Scoring ",length(groups)," tiles with up to ",workers," workers")
  res <- parallel::mclapply(ids,score,mc.cores=min(workers,length(ids)),
                            mc.set.seed=FALSE,mc.allow.recursive=FALSE)
  failed <- which(!vapply(res,is.data.frame,TRUE))
  if(length(failed))stop("Scoring failed at tile ",failed[1L],". ",as.character(res[[failed[1L]]]))
  a <- do.call(rbind,res[seq_along(cells)])
  t <- do.call(rbind,res[length(cells)+seq_along(net)])
  stopifnot(nrow(a)==sum(ok),nrow(t)==length(truth))
  s <- c(median_MAE=mean(abs(a$median-obs[ok])),CRPS=mean(a$CRPS),NLPD=mean(a$NLPD),
     coverage=mean(a$cover),width=mean(a$upper-a$lower),IS95=mean(a$IS95),
     total_CRPS=mean(t$CRPS),total_coverage=mean(t$cover),total_width=mean(t$upper-t$lower),
     total_IS95=mean(t$IS95))
  # Return point scores in the original column-major cell layout.
  at <- rep(NA_integer_,length(ok))
  at[ok] <- seq_len(nrow(a))
  point <- a[at,,drop=FALSE]
  rownames(point) <- NULL
  list(metrics=s,point=point,totals=data.frame(time=d$time[d$te],n=rowSums(ok),
       observed=truth,mean=rowSums(pr$mean*ok),t[1:6]))
}

# Exact plug-in Poisson scores. The underlying fixed coefficient fit is kept intact.
plugin_scores <- function(d,mu) {
  m <- mu[d$mask]; y <- d$Y[d$te,][d$mask]
  if(max(m)>1e8)return(numeric())
  cr <- (y-m)*(2*ppois(y,m)-1)+2*m*dpois(y,m)-
     m*(besselI(2*m,0,TRUE)+besselI(2*m,1,TRUE))
  c(median_MAE=mean(abs(qpois(.5,m)-y)),CRPS=mean(cr),NLPD=-mean(dpois(y,m,log=TRUE)))
}
