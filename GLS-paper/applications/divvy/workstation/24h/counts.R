args <- commandArgs(TRUE)
root <- normalizePath(args[1])
source(file.path(root,"24h/data.R"))
method <- args[2]
W <- A/pmax(rowSums(A),1)
month <- substr(ts,6,7); y <- c(t(Yall[target,]))
m <- rep(month,each=24); celltime <- rep(ts,each=24); tr <- rep(seq_along(ts) %in% train_for(val),each=24); va <- celltime>="2026-07-16" & m=="07"; te <- m=="08"
clock <- as.factor(rep(substr(ts,12,13),each=24))
day <- factor(rep(format(as.Date(ts),"%u"),each=24))
calendar <- model.matrix(~clock+day)
history <- function(h,logscale=TRUE) {
  z <- Yall[origin-(h-1L),,drop=FALSE]; if(logscale) z <- log1p(z)
  cbind(own=c(t(z)),neighbor=c(t(z%*%t(W))))
}
save_predictions <- function(name,values) {
  mat <- matrix(values,ncol=24,byrow=TRUE);colnames(mat) <- ids
  stopifnot(all(is.finite(mat)),all(mat>=0),nrow(mat)==168)
  write.csv(data.frame(timestamp=ts[month=="08"],mat),paste0(name,".csv"),row.names=FALSE)
}
logfit <- function(x,ridge) {
  xt <- x[tr,,drop=FALSE]; b0 <- rep(0,ncol(x)); b0[1] <- log(mean(y[tr]))
  penalty <- c(0,rep(ridge,ncol(x)-1))
  objective <- function(b){eta<-drop(xt%*%b);mean(exp(eta)-y[tr]*eta)+sum(penalty*b^2)/2}
  gradient <- function(b) drop(crossprod(xt,exp(xt%*%b)-y[tr]))/nrow(xt)+penalty*b
  res <- optim(b0,objective,gradient,method="BFGS",control=list(maxit=500,reltol=1e-10))
  stopifnot(res$convergence==0);exp(drop(x%*%res$par))
}
pick <- function(name, candidates) {
  mae <- sapply(candidates,function(mu)mean(abs(mu[va]-y[va])))
  best <- which.min(mae)
  data.frame(method=name,setting=names(candidates),July_MAE=mae,chosen=seq_along(mae)==best)
}
# Two identity-link count regimes selected by predecessor activity. Positive
# time-slot baselines and nonnegative autoregressive slopes in each regime.
z <- history(1,FALSE); thresholds <- unique(as.numeric(quantile(z[tr,"neighbor"],c(.25,.5,.75))))
threshold_fit <- function(cut){
  hi <- z[,"neighbor"]>cut
  x <- cbind(model.matrix(~clock-1),z*!hi,z*hi)
  xt <- x[tr,]; obs <- y[tr]
  fn <- function(b){mu<-drop(xt%*%b);mean(mu-obs*log(mu))}
  gr <- function(b)drop(crossprod(xt,1-obs/drop(xt%*%b)))/nrow(xt)
  res <- optim(c(rep(2,8),rep(.2,4)),fn,gr,method="L-BFGS-B",
    lower=c(rep(.001,8),rep(0,4)),control=list(maxit=1500))
  stopifnot(res$convergence==0); drop(x%*%res$par)
}
if (method != "sa-PGSS") {
  if (method %in% c("PNAR1","PNAR2")) {
    order <- match(method,c("PNAR1","PNAR2"))
    x <- cbind(calendar,do.call(cbind,lapply(seq_len(order),history)))
    fit <- function(setting) logfit(x,0)
    settings <- "clock_weekday"
  } else if (method=="Ridge-PNAR2") {
    x <- cbind(calendar,history(1),history(2))
    fit <- function(setting) logfit(x,as.numeric(setting))
    settings <- c(.001,.01,.1,1)
  } else {
    fit <- threshold_fit
    settings <- thresholds
  }
  tuning <- pick(method,setNames(lapply(settings,fit),settings))
  selected <- settings[tuning$chosen]
  source(file.path(root,"design.R"))
  values <- numeric()
  for (i in 1:3) {
    tr <- rep(seq_along(ts) %in% train_for(blocks[[i]]),each=24)
    test <- celltime>=divvy_refits[i] & celltime<divvy_refits[i+1]
    values <- c(values,fit(selected)[test])
  }
  save_predictions(method,values)
  write.csv(tuning,paste0(method,"-tuning.csv"),row.names=FALSE)
  quit(status=0)
}
source(file.path(root,"../../../experiments/directed-grid/benchmarks/sa_pgss_filter.R"))
grid <- expand.grid(discount_centre=c(.3,.7,.95),ar_coefficient=.9,innovation_sd=c(.15,.5))
forecast <- function(y,rows,spec,n,seed) {
  set.seed(seed)
  centre <- qlogis(spec$discount_centre)
  advance <- function(z) rnorm(n,centre+spec$ar_coefficient*(z-centre),spec$innovation_sd)
  z <- rnorm(n,centre,spec$innovation_sd/sqrt(1-spec$ar_coefficient^2))
  a <- rep(1,n); b <- a/max(mean(head(y,8)),.1); last <- 0L
  out <- matrix(0,length(rows),4)
  for(i in seq_along(rows)) {
    t <- rows[i]; cut <- findInterval(origin[t],target)
    while(last<cut) {
      last <- last+1L
      z <- advance(z); d <- clamp(plogis(z),1e-5,1-1e-5)
      a <- a*d; b <- b*d
      ll <- dnbinom(y[last],size=a,prob=b/(b+1),log=TRUE)
      w <- exp(ll-max(ll)); ix <- systematic_resample(w/sum(w))
      a <- a[ix]+y[last]; b <- b[ix]+1; z <- z[ix]
    }
    aa <- a; bb <- b; zz <- z
    for(step in seq_len(t-cut)) {
      zz <- advance(zz); d <- clamp(plogis(zz),1e-5,1-1e-5)
      aa <- aa*d; bb <- bb*d
      simulated <- rnbinom(n,size=aa,prob=bb/(bb+1))
      if(step<t-cut) { aa <- aa+simulated; bb <- bb+1 }
    }
    out[i,] <- c(mean(a/b),quantile(simulated,c(.025,.975),type=1),
                 log_mean_exp(dnbinom(y[t],size=aa,prob=bb/(bb+1),log=TRUE)))
  }
  out
}
test <- unlist(blocks)
j <- as.integer(args[3])
losses <- sapply(seq_len(nrow(grid)),function(k)
  mean(abs(forecast(Y[,j],val,grid[k,],100,4100+j)[,1]-Y[val,j])))
best <- which.min(losses)
dist <- as.data.frame(forecast(Y[,j],test,grid[best,],300,4100+j))
names(dist) <- c("Prediction","Lower95","Upper95","LogPredictive")
tuning <- data.frame(edge=ids[j],grid,July_MAE=losses,chosen=seq_along(losses)==best)
saveRDS(list(id=ids[j],timestamp=ts[test],dist=dist,tuning=tuning),sprintf("sa-PGSS-edge-%02d.rds",j))
