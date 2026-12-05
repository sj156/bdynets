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
tuning <- list()
for(p in 1:2) {
  hist <- do.call(cbind,lapply(seq_len(p),history))
  options <- list(clock_weekday=logfit(cbind(calendar,hist),0))
  tuning[[p]] <- pick(paste0("PNAR",p),options)
}
x <- cbind(calendar,history(1),history(2))
ridge <- c(.001,.01,.1,1)
tuning[[3]] <- pick("Ridge-PNAR2",setNames(lapply(ridge,function(r)logfit(x,r)),ridge))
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
tuning[[4]] <- pick("Threshold-NAR",setNames(lapply(thresholds,threshold_fit),thresholds))
tune <- do.call(rbind,tuning)
choice <- setNames(tune$setting[tune$chosen],tune$method[tune$chosen])
pieces <- list()
source(file.path(root,"design.R"))
starts <- divvy_refits
for(i in 1:3){
  tr <- celltime<starts[i]; testblock <- celltime>=starts[i] & celltime<starts[i+1]
  for(p in 1:2){
    name <- paste0("PNAR",p)
    cal <- calendar
    mu <- logfit(cbind(cal,do.call(cbind,lapply(seq_len(p),history))),0)
    pieces[[name]] <- c(pieces[[name]],mu[testblock])
  }
  mu <- logfit(x,as.numeric(choice[["Ridge-PNAR2"]]))
  pieces[["Ridge-PNAR2"]] <- c(pieces[["Ridge-PNAR2"]],mu[testblock])
  mu <- threshold_fit(as.numeric(choice[["Threshold-NAR"]]))
  pieces[["Threshold-NAR"]] <- c(pieces[["Threshold-NAR"]],mu[testblock])
}
for(name in names(pieces)) save_predictions(name,pieces[[name]])
source(file.path(root,"../../../experiments/directed-grid/benchmarks/sa_pgss_filter.R"))
summer <- Yall[target,]; val <- ts>="2026-07-16" & month=="07"; test <- month=="08"
grid <- expand.grid(discount_centre=c(.3,.7,.95),ar_coefficient=.9,innovation_sd=c(.15,.5))
cfg <- list(prior_shape=1,prior_window=8L,validation_end=sum(ts<"2026-07-16"),total=sum(month!="08"))
result <- matrix(NA_real_,sum(test),24)
lower <- upper <- logprob <- result
logs <- list()
for(j in seq_along(ids)) {
  july <- lapply(seq_len(nrow(grid)),function(i)filter_one_edge(summer[month!="08",j],
    rep(NA_real_,cfg$total),grid[i,],100L,4100+j,cfg)$Prediction)
  loss <- sapply(july,function(mu)mean(abs(mu-summer[val,j])))
  best <- which.min(loss)
  logs[[j]] <- data.frame(edge=ids[j],grid,July_MAE=loss,chosen=seq_along(loss)==best)
  final <- modifyList(cfg,list(total=nrow(summer),validation_end=sum(month!="08")))
  dist <- filter_one_edge(summer[,j],rep(NA_real_,nrow(summer)),grid[best,],300L,4100+j,final)
  result[,j] <- dist$Prediction
  lower[,j] <- dist$Lower95
  upper[,j] <- dist$Upper95
  logprob[,j] <- dist$LogPredictive
}
saveRDS(list(timestamp=ts[test],ids=ids,lower=lower,upper=upper,logprob=logprob),"sa-PGSS-distribution.rds")
save_predictions("sa-PGSS",c(t(result)))
write.csv(do.call(rbind,logs),"sa-PGSS-tuning.csv",row.names=FALSE)
write.csv(do.call(rbind,tuning),"PNAR-tuning.csv",row.names=FALSE)
