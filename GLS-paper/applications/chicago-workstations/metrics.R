# Predictive samples are time by receiver by chain-balanced draw.
# Scores share one test mask. Sum across valid receivers *inside* each draw.
mean_scores <- function(d, mu) {
  y <- d$Y[d$te,,drop=FALSE]
  stopifnot(identical(dim(y),dim(mu)), all(is.finite(mu)), all(mu>=0),
            identical(dim(d$mask),dim(y)), all(rowSums(d$mask)>0),
            all(d$quality[d$te,,drop=FALSE]==d$mask))
  diff <- (mu-y)*d$mask
  e <- diff[d$mask]
  big <- max(abs(e))
  c(n=length(e),origins=nrow(y),MAE=mean(abs(e)),
    RMSE=if(big>0)big*sqrt(mean((e/big)^2)) else 0,
    bias=mean(e),total_MAE=mean(abs(rowSums(diff))))
}

# Count noise integrated analytically when locating the lower median.
rate_median <- function(lambda, start) {
  k <- floor(start)
  j <- seq_along(k)
  for(ii in seq_len(128)) {
    if(!length(j))break
    v <- lambda[j,,drop=FALSE]
    cdf <- rowMeans(ppois(k[j],v))
    prev <- cdf-rowMeans(dpois(k[j],v))
    s <- as.integer(cdf<.5)-as.integer(prev>=.5)
    k[j] <- k[j]+s
    j <- j[s!=0]
  }
  if(length(j)){
    # A very dispersed sample can place the starting value far from the median.
    for(r in j){
      left <- -1; right <- max(1,ceiling(max(lambda[r,])*2))
      while(mean(ppois(right,lambda[r,]))<.5) right <- right*2
      while(right-left>1) {
        mid <- floor((left+right)/2)
        if(mean(ppois(mid,lambda[r,]))<.5) left <- mid else right <- mid
      }
      k[r] <- right
    }
  }
  stopifnot(all(k>=0))
  k
}

# Bound temporary memory independently of network size.
dist_scores <- function(y,v,lambda=NULL) {
  m <- ncol(v); stopifnot(nrow(v)==length(y),m>=2L)
  weights <- (2*seq_len(m)-m-1)/m^2
  out <- matrix(NA_real_,nrow(v),7,
    dimnames=list(NULL,c("median","lower","upper","CRPS","cover","IS95","NLPD")))
  for(i in seq(1L,nrow(v),by=512L)) {
    ii <- i:min(i+511L,nrow(v))
    vv <- v[ii,,drop=FALSE]
    sortv <- vapply(seq_along(ii),function(j)sort(vv[j,],method="quick"),numeric(m))
    lo <- sortv[ceiling(.025*m),]; hi <- sortv[ceiling(.975*m),]; z <- y[ii]
    med <- sortv[ceiling(.5*m),]
    score <- rowMeans(abs(vv-z))-c(crossprod(weights,sortv))
    lp <- rep(NA_real_,length(ii))
    if(!is.null(lambda)){
      l <- lambda[ii,,drop=FALSE]
      med <- rate_median(l,med)
      logp <- dpois(z,l,log=TRUE)
      sh <- matrixStats::rowMaxs(logp)
      lp <- -(sh+log(rowMeans(exp(logp-sh))))
      stopifnot(all(is.finite(lp)))
    }
    out[ii,] <- cbind(med,lo,hi,score,lo<=z&z<=hi,hi-lo+40*(pmax(0,z-hi)+pmax(0,lo-z)),lp)
  }
  stopifnot(all(is.finite(out[,1:6])),all(out[,"CRPS"]>=-1e-7))
  as.data.frame(out)
}

posterior_scores <- function(d,pr) {
  obs <- d$Y[d$te,,drop=FALSE]; ok <- d$mask
  D <- dim(pr$y)[3]; N <- length(obs)
  stopifnot(identical(pr$rows,as.integer(d$te)),is.null(pr$nb_size),
    identical(dim(pr$y),dim(pr$lambda)),all(dim(pr$y)==c(dim(obs),D)),
    all(is.finite(pr$lambda)),all(pr$lambda>=0),all(is.finite(pr$y)))
  joint <- vapply(seq_len(D),function(i)rowSums(pr$y[,,i]*ok),numeric(nrow(obs)))
  totals <- rowSums(obs*ok)
  t <- dist_scores(totals,joint)
  cells <- vector("list",ceiling(N/512L))
  y <- pr$y; lam <- pr$lambda
  dim(y) <- dim(lam) <- c(N,D)
  for(j in seq_along(cells)){
    ii <- ((j-1L)*512L+1L):min(j*512L,N)
    cells[[j]] <- dist_scores(obs[ii],y[ii,,drop=FALSE],lam[ii,,drop=FALSE])
  }
  point <- do.call(rbind,cells)
  a <- point[c(ok),,drop=FALSE]
  s <- c(median_MAE=mean(abs(a$median-obs[ok])),CRPS=mean(a$CRPS),NLPD=mean(a$NLPD),
     coverage=mean(a$cover),width=mean(a$upper-a$lower),IS95=mean(a$IS95),
     total_CRPS=mean(t$CRPS),total_coverage=mean(t$cover),total_width=mean(t$upper-t$lower),
     total_IS95=mean(t$IS95))
  list(metrics=s,point=point,totals=data.frame(time=d$time[d$te],n=rowSums(ok),
      observed=totals,mean=rowSums(pr$mean*ok),t[1:6]))
}

# Exact plug-in Poisson scores. The underlying fixed coefficient fit is kept intact.
plugin_scores <- function(d,mu) {
  m <- mu[d$mask]; y <- d$Y[d$te,][d$mask]
  if(max(m)>1e8)return(numeric())
  cr <- (y-m)*(2*ppois(y,m)-1)+2*m*dpois(y,m)-
     m*(besselI(2*m,0,TRUE)+besselI(2*m,1,TRUE))
  c(median_MAE=mean(abs(qpois(.5,m)-y)),CRPS=mean(cr),NLPD=-mean(dpois(y,m,log=TRUE)))
}
