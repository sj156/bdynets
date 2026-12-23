source("compile-prediction.R")
source("fit.R")
root <- Sys.getenv("DIVVY_OUTPUT","results")
out <- file.path(root,"prediction")
sc <- readRDS(file.path(out,"by-chain.rds"))
jobs <- expand.grid(id=1:4,method=c("graphMoDE","MoDE"),stringsAsFactors=FALSE)
both <- panel$Y[,1:360]
test <- both[,193:360]
peak <- 68L
stopifnot(colnames(test)[peak]=="2026-06-10 19:00:00")
gh <- quadrature(121L)
score <- function(j){
  f <- readRDS(file.path(root,sprintf("%s-%d.rds",jobs$method[j],jobs$id[j])))
  cum <- matrix(0,16800,181)
  big <- matrix(0,100,168)
  pars <- vector("list",length(f$snap))
  trace <- vector("list",length(f$snap))
  for(i in seq_along(f$snap)){
    it <- as.integer(names(f$snap)[i]); z <- f$z[it,]
    x <- future_rates(both,168L,z,f$d[it,],f$snap[[i]],m0,gh)
    pars[[i]] <- list(mu=x$mu,v=x$v,z=z)
    mat <- cdf_grid(x$mu,x$v,gh,180L)
    cum <- cum + mat[z+rep(10L*(0:167),each=100L),]
    big <- big+x$pred
    ix <- c(9L,17L)
    trace[[i]] <- data.frame(method=jobs$method[j],chain=jobs$id[j],sweep=it,
       station=panel$sites$name[ix],order=z[ix],size=tabulate(z,10)[z[ix]],
       log_rate_mean=x$mu[z[ix],peak],log_rate_var=x$v[z[ix],peak],
       forecast=x$pred[ix,peak])
  }
  gap <- abs(big/length(f$snap)-sc[[j]]$mean)
  list(pars=pars,cdf=cum/length(f$snap),diff=cbind(jobs[j,],maxdiff=max(gap),spikediff=max(gap[,peak]),maediff=mean(gap)),
       trace=do.call(rbind,trace))
}
ans <- parallel::mclapply(1:8,score,mc.cores=min(8L,as.integer(Sys.getenv("PILOT_CORES","8"))),
                          mc.preschedule=FALSE,mc.set.seed=FALSE)
stopifnot(all(vapply(ans,is.list,TRUE)))
qc <- do.call(rbind,lapply(ans,"[[","diff"))
print(qc)
write.csv(qc,file.path(out,'quadrature.csv'),row.names=FALSE)
trace <- do.call(rbind,lapply(ans,"[[","trace"))
write.csv(trace,file.path(out,'spike.csv'),row.names=FALSE)
allp <- read.csv(file.path(out,"forecasts.csv"))
stopifnot(identical(allp$observed,as.vector(test)),nrow(allp)==16800L)
scores <- list()
for(m in unique(jobs$method)){
   ix <- which(jobs$method==m)
   cdf <- Reduce("+",lapply(ans[ix],"[[","cdf"))/4
   stopifnot(min(cdf)>=0,max(cdf)<=1+1e-10)
   bounds <- sapply(c(.05,.5,.95),function(p)rowSums(cdf < p))
   # Handle very large quantiles without truncating. Re-evaluate the selected
   # station-hours as a Poisson mixture at each candidate integer.
   if(any(bounds>180)){
     pos <- which(bounds>180,arr.ind=TRUE)
     for(l in 1:nrow(pos)){
       i <- pos[l,1];j <- pos[l,2]; target <- c(.05,.5,.95)[j]
       r <- (i-1)%%100+1; t <- (i-1)%/%100+1
       parms <- do.call(rbind,lapply(ix,function(ind){
         vapply(ans[[ind]]$pars,function(z){
           k <- z$z[r]
           c(z$mu[k,t],z$v[k,t])
         },numeric(2)) |> base::t()
       }))
       rates <- exp(outer(sqrt(parms[,2]),gh[,1])+parms[,1])
       f0 <- function(n)mean(drop(matrix(ppois(n,rates),nrow=nrow(rates))%*%gh[,2]))>=target
       lo <- 180;hi <- 10000
       stopifnot(!f0(lo),f0(hi))
       while(hi>lo+1){
         mid <- (lo+hi)%/%2
         if(f0(mid))hi <- mid else lo <- mid
       }
       bounds[i,j] <- hi
     }
   }
   stopifnot(all(bounds[,1]<=bounds[,2]),all(bounds[,2]<=bounds[,3]))
   colnames(bounds) <- paste(m,c('q05','q50','q95'),sep="_")
   scores[[m]] <- data.frame(method=m,median_MAE=mean(abs(as.vector(test)-bounds[,2])),
           coverage90=mean(test>=bounds[,1]&test<=bounds[,3]),width90=mean(bounds[,3]-bounds[,1]))
   allp <- cbind(allp,bounds)
}
print(do.call(rbind,scores))
write.csv(do.call(rbind,scores),file.path(out,"quantile-scores.csv"),row.names=FALSE)
write.csv(allp,file.path(out,"quantiles.csv"),row.names=FALSE)
print(allp[(peak-1)*100+c(9,17),])
