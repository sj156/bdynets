# Predict from a chain-balanced grid of stored states, without modifying any fit.
source("compile-prediction.R")
source("fit.R")
cores <- as.integer(Sys.getenv("PILOT_CORES","8"))
gh <- quadrature(61L)
both <- panel$Y[,1:360]
test <- panel$Y[,193:360]
stopifnot(sum(test)==54199L,isTRUE(all.equal(sum(gh[,2]),1)))
methods <- c("graphMoDE","MoDE")
jobs <- expand.grid(id=1:4,method=methods,stringsAsFactors=FALSE)
root <- Sys.getenv("DIVVY_OUTPUT","results")
out <- file.path(root,"prediction")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
logadd <- function(a,b){large<-pmax(a,b);large+log1p(exp(pmin(a,b)-large))}
score_job <- function(j){
  f <- readRDS(file.path(root,sprintf("%s-%d.rds",jobs$method[j],jobs$id[j])))
  h <- f$meta$hash
  stopifnot(identical(h,vapply(names(h),function(x)digest::digest(file=x,algo="sha256"),"")),
            f$i==4000L,identical(as.integer(names(f$snap)),seq(2010L,4000L,10L)))
  pred <- matrix(0,100,168); lp <- pred-Inf
  peak <- data.frame(mu=-Inf,v=-Inf,maxmean=-Inf)
  diffll <- 0
  for(idx in names(f$snap)){
    it <- as.integer(idx)
    z <- f$z[it,]; a <- f$snap[[idx]]
    ll <- sum(dpois(train,exp(t(a[,z])),log=TRUE))
    diffll <- max(diffll,abs(ll-f$stats[it,"logLik"]))
    x <- future_rates(both,168L,z,f$d[it,],a,m0,gh)
    stopifnot(all(is.finite(x$logp)),all(x$logp<1e-9),all(is.finite(x$pred)),min(x$pred)>0)
    peak[1,] <- pmax(unlist(peak),c(max(x$mu),max(x$v),max(x$pred)))
    pred <- pred+x$pred
    lp <- logadd(lp,x$logp)
  }
  stopifnot(diffll<1e-6)
  list(mean=pred/length(f$snap),logp=lp-log(length(f$snap)),
       check=cbind(jobs[j,],peak,max_likelihood_error=diffll))
}
sc <- parallel::mclapply(seq_len(nrow(jobs)),score_job,mc.cores=min(8,cores),mc.preschedule=FALSE,mc.set.seed=FALSE)
stopifnot(all(vapply(sc,function(x)is.list(x)&&!is.null(x$mean),logical(1))))
write.csv(do.call(rbind,lapply(sc,"[[","check")),file.path(out,"checks.csv"),row.names=FALSE)
combine <- function(z){
 list(mean=Reduce("+",lapply(z,"[[","mean"))/length(z),
      logp=Reduce(logadd,lapply(z,"[[","logp"))-log(length(z)))
}
ensemble <- lapply(methods,function(m)combine(sc[jobs$method==m]))
scores <- function(s,ix=seq_along(test)){
  delta <- test[ix]-s$mean[ix]
  data.frame(station_hours=length(ix),MAE=mean(abs(delta)),RMSE=sqrt(mean(delta^2)),
             NLPD=-mean(s$logp[ix]),bias=mean(-delta))
}
sheet <- function(ix=seq_along(test)){
  rbind(cbind(data.frame(id=0L,method=methods),do.call(rbind,lapply(ensemble,scores,ix=ix))),
        cbind(jobs,do.call(rbind,lapply(sc,scores,ix=ix))))
}
all <- sheet()
print(all)
write.csv(all,file.path(out,"scores.csv"),row.names=FALSE)
hours <- rep(1:168,each=100)
dates <- rep(substr(colnames(test),1,10),each=100)
ix <- seq_along(test)
days <- do.call(rbind,lapply(unique(dates),function(day)cbind(date=day,sheet(ix[dates==day])[1:2,])))
print(days)
write.csv(days,file.path(out,"daily.csv"),row.names=FALSE)
# Exclude the flagged station for the full week from scoring only.
sensitivity <- sheet(ix[rep(1:100,168)!=25L])
write.csv(sensitivity,file.path(out,"omit-clinton.csv"),row.names=FALSE)
point <- data.frame(id=rep(rownames(test),168),time=rep(colnames(test),each=100),observed=as.vector(test),
                    graphMoDE=as.vector(ensemble[[1]]$mean),MoDE=as.vector(ensemble[[2]]$mean),
                    graph_logp=as.vector(ensemble[[1]]$logp),mode_logp=as.vector(ensemble[[2]]$logp))
write.csv(point,file.path(out,"forecasts.csv"),row.names=FALSE)
saveRDS(sc,file.path(out,"by-chain.rds"))
