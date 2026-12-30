# Twelve whole months. Use the same monthly blocks for every method and site.
month_weights <- function(n) {
  stopifnot(n==12L)
  set.seed(982202L,kind="Mersenne-Twister",sample.kind="Rejection")
  starts <- matrix(sample.int(n,5000L*4L,replace=TRUE),5000L,4L)
  idx <- do.call(cbind,lapply(0:2,function(offset)(starts-1L+offset)%%n+1L))
  rbind(rep(1,n),t(apply(idx,1,tabulate,nbins=n)),diag(n))
}

# The first row is the realized score, the next 5000 are month resamples,
# and the last 12 are the scores for individual months.
score_matrix <- function(d,mu,points,totals,W) {
  obs <- d$Y[d$te,,drop=FALSE]
  ok <- d$mask
  stopifnot(identical(dim(mu),dim(obs)),all(is.finite(mu)),min(mu)>=0,
            identical(dim(obs),dim(ok)),all(rowSums(ok)>0),
            all(ok==d$quality[d$te,,drop=FALSE]))
  month <- row(ok)[ok]
  e <- mu[ok]-obs[ok]
  y <- obs[ok]
  scale <- max(1,max(abs(e)))
  if(is.null(points))points <- data.frame(median=rep(NA_real_,length(e)),
    CRPS=NA_real_,NLPD=NA_real_,cover=NA_real_,IS95=NA_real_,lower=NA_real_,upper=NA_real_)
  stopifnot(nrow(points)==length(y))
  by_month <- rowsum(cbind(n=1,RMSE=(e/scale)^2,MAE=abs(e),bias=e,
      median_MAE=abs(y-points$median),CRPS=points$CRPS,NLPD=points$NLPD,
      coverage=as.numeric(points$cover),width=points$upper-points$lower,IS95=points$IS95),month)
  # Explicitly retain infinite negative log scores for missed positive events.
  misses <- is.infinite(by_month[,"NLPD"])
  if (any(misses)) by_month[misses,"NLPD"] <- 0
  S <- W %*% by_month
  S <- S[, -1,drop=FALSE]/S[,1]
  if (any(misses)) S[rowSums(W[,misses,drop=FALSE])>0,"NLPD"] <- Inf
  S[,"RMSE"] <- scale*sqrt(S[,"RMSE"])
  if(is.null(totals))totals <- data.frame(median=rep(NA_real_,nrow(obs)),
    CRPS=NA_real_,coverage=NA_real_,IS95=NA_real_,width=NA_real_)
  net_y <- rowSums(obs*ok)
  net_e <- rowSums((mu-obs)*ok)
  net_scale <- max(1,max(abs(net_e)))
  Z <- W %*% cbind(total_RMSE=(net_e/net_scale)^2,total_bias=net_e,total_MAE=abs(net_e),
       total_median_MAE=abs(net_y-totals$median),total_CRPS=totals$CRPS,
       total_coverage=totals$coverage,total_width=totals$width,total_IS95=totals$IS95)/rowSums(W)
  Z[,"total_RMSE"] <- net_scale*sqrt(Z[,"total_RMSE"])
  cbind(S,Z)
}

paired_scores <- function(replicates) {
  contrast <- function(m,r) {
    z <- replicates[[m]]-replicates[[r]]
    keep <- apply(z,2,function(x)all(is.finite(x)))
    if(!any(keep))return(NULL)
    b <- z[2:5001,keep,drop=FALSE]
    data.frame(model=m,reference=r,metric=colnames(b),difference=z[1,keep],
      lower=apply(b,2,quantile,.025),upper=apply(b,2,quantile,.975))
  }
  do.call(rbind,lapply(intersect(c("gls","re"),names(replicates)),function(m)
    do.call(rbind,lapply(setdiff(names(replicates),m),function(r)contrast(m,r)))))
}

group_ranges <- function(grp,W) {
  if(!length(grp))return(NULL)
  calc <- function(a,x,label){
    do.call(rbind,lapply(split(seq_len(nrow(a)),list(a$group,a$metric)),function(i) {
      stopifnot(length(i)==12,all(diff(a$row[i])>0))
      b <- (W[2:5001,]%*%x[i])/12
      data.frame(contrast=label,group=a$group[i[1]],metric=a$metric[i[1]],
        difference=mean(x[i]),lower=quantile(b,.025),upper=quantile(b,.975))
    }))
  }
  out <- do.call(rbind,lapply(names(grp),function(m)
      calc(grp[[m]],grp[[m]]$difference,paste(m,"minus shuffled"))))
  if(all(c("gls","re")%in%names(grp))){
    keys <- c("group","metric","time","observed","n","row")
    stopifnot(identical(grp$gls[keys],grp$re[keys]))
    out <- rbind(out,calc(grp$re,grp$re$joint-grp$gls$joint,"re minus gls"))
  }
  out
}
