# Verify the eight chain files and the held-out comparisons from disk.
source("fit.R")
root <- Sys.getenv("DIVVY_OUTPUT","results")
out <- file.path(root,"prediction")
readout <- function(x)read.csv(file.path(out,x))
test <- panel$Y[,193:360]
sc <- readRDS(file.path(out,"by-chain.rds"))
scores <- readout("scores.csv")
p <- readout("quantiles.csv")
q <- readout("quantile-scores.csv")
checks <- readout("checks.csv")
stopifnot(identical(p$observed,as.vector(test)),
          identical(p$id,rep(rownames(test),168L)),identical(p$time,rep(colnames(test),each=100)),
          all(readout("quadrature.csv")$maxdiff < 1e-6),max(checks$max_likelihood_error)<1e-6)
methods <- c("graphMoDE","MoDE")
records <- list()
calc <- function(pred,lp,y){
  c(MAE=mean(abs(pred-y)),RMSE=sqrt(mean((pred-y)^2)),NLPD=-mean(lp),bias=mean(pred-y))
}
verify <- function(a,b)stopifnot(max(abs(unname(a)-unname(as.numeric(b))))<1e-9)
for(m in methods){
  ix <- which(checks$method==m)
  for(j in ix){
    id <- checks$id[j]
    fit <- readRDS(file.path(root,sprintf("%s-%d.rds",m,id)))
    stopifnot(fit$i==4000,fit$meta$warmup==2000,fit$meta$method==m,fit$meta$chain==id,
              identical(fit$meta$hash,vapply(names(fit$meta$hash),function(x)digest::digest(file=x,algo="sha256"),"")),
              identical(fit$z[4000,],fit$state$z),identical(fit$d[4000,],fit$state$d),
              identical(fit$state$a,fit$snap[["4000"]]),identical(fit$meta$ids,rownames(test)))
    a <- calc(sc[[j]]$mean,sc[[j]]$logp,test)
    verify(a,scores[scores$method==m & scores$id==id,names(a)])
  }
  pred <- Reduce('+',lapply(sc[ix],"[[","mean"))/4
  lp <- log(Reduce('+',lapply(sc[ix],function(y)exp(y$logp)))/4)
  verify(pred,p[[m]]);verify(lp,p[[if(m=="graphMoDE") "graph_logp" else "mode_logp"]])
  a <- calc(pred,lp,test)
  verify(a,scores[scores$method==m & scores$id==0,names(a)])
  bounds <- as.matrix(p[paste0(m,c("_q05","_q50","_q95"))])
  b <- c(mean(abs(bounds[,2]-p$observed)),mean(bounds[,1]<=p$observed&p$observed<=bounds[,3]),
         mean(bounds[,3]-bounds[,1]))
  verify(b,q[q$method==m,-1])
  for(drop in 1:4){
    sel <- ix[-drop]
    fit <- Reduce('+',lapply(sc[sel],"[[","mean"))/3
    l <- log(Reduce('+',lapply(sc[sel],function(y)exp(y$logp)))/3)
    records[[length(records)+1L]] <- data.frame(method=m,excluded=paste("chain",drop),
         as.list(calc(fit,l,test)))
  }
  for(key in c("2026-06-10 19:00:00",unique(substr(p$time,1,10)))){
    k <- !startsWith(p$time,key)
    records[[length(records)+1L]] <- data.frame(method=m,excluded=key,as.list(calc(pred[k],lp[k],test[k])))
  }
}
tab <- do.call(rbind,records)
write.csv(tab,file.path(out,'exclusions.csv'),row.names=FALSE)
print(tab)
cat("Verified run identities, eight forecasts, ensemble scores and quantile summaries.\n")
