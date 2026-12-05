method <- match.arg(commandArgs(TRUE)[2],c("PNAR1","PNAR2","Ridge-PNAR2","Threshold-NAR","sa-PGSS"))
root <- normalizePath(commandArgs(TRUE)[1])
zip <- file.path(root,"divvy-24-od-202511-202610-workdays.zip")
readm <- function(n,...) read.csv(unz(zip,n),...)
panel <- readm("calendar-history.csv"); ids <- readm("edges.csv")$Edge
A <- as.matrix(readm("A.csv",header=FALSE)); W <- A/pmax(rowSums(A),1)
target <- which(panel$is_workday==1 & panel$timestamp>="2026-06" & panel$timestamp<"2026-09")
Yall <- as.matrix(panel[ids]); ts <- panel$timestamp[target]
month <- substr(ts,6,7); y <- c(t(Yall[target,]))
m <- rep(month,each=24); celltime <- rep(ts,each=24); tr <- celltime<"2026-07-16"; va <- celltime>="2026-07-16" & m=="07"; te <- m=="08"
clock <- as.factor(rep(substr(ts,12,13),each=24))
day <- factor(rep(format(as.Date(ts),"%u"),each=24))
calendar <- model.matrix(~clock+day)
history <- function(h,logscale=TRUE) {
  z <- Yall[target-h,,drop=FALSE]; if(logscale) z <- log1p(z)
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
    tr <- celltime<divvy_refits[i]
    test <- celltime>=divvy_refits[i] & celltime<divvy_refits[i+1]
    values <- c(values,fit(selected)[test])
  }
  save_predictions(method,values)
  write.csv(tuning,paste0(method,"-tuning.csv"),row.names=FALSE)
  quit(status=0)
}
source(file.path(root,"../../../experiments/directed-grid/benchmarks/sa_pgss_filter.R"))
summer <- Yall[target,]; val <- ts>="2026-07-16" & month=="07"; test <- month=="08"
grid <- expand.grid(discount_centre=c(.3,.7,.95),ar_coefficient=.9,innovation_sd=c(.15,.5))
cfg <- list(prior_shape=1,prior_window=8L,validation_end=sum(ts<"2026-07-16"),total=sum(month!="08"))
j <- as.integer(commandArgs(TRUE)[3])
stopifnot(length(j)==1L,j %in% seq_along(ids))
july <- lapply(seq_len(nrow(grid)),function(i)filter_one_edge(summer[month!="08",j],
  rep(NA_real_,cfg$total),grid[i,],100L,4100+j,cfg)$Prediction)
loss <- sapply(july,function(mu)mean(abs(mu-summer[val,j])))
best <- which.min(loss)
tuning <- data.frame(edge=ids[j],grid,July_MAE=loss,chosen=seq_along(loss)==best)
final <- modifyList(cfg,list(total=nrow(summer),validation_end=sum(month!="08")))
dist <- filter_one_edge(summer[,j],rep(NA_real_,nrow(summer)),grid[best,],300L,4100+j,final)
saveRDS(list(id=ids[j],timestamp=ts[test],dist=dist,tuning=tuning),
        sprintf("sa-PGSS-edge-%02d.rds",j))
