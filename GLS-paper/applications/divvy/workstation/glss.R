library(bdynets)
args <- commandArgs(TRUE)
root <- normalizePath(args[1]); arm <- args[2]; smoke <- args[3]=="smoke"
block <- as.integer(args[4])
starts <- c("2026-08-03","2026-08-12","2026-08-21","2026-09")
lags <- switch(arm,no_recent=c(8,56),reference=c(1,2,3,4,8,56))
zip <- file.path(root,"divvy-summer-common-inputs.zip")
readm <- function(n,...) read.csv(unz(zip,n),...)
tab <- do.call(rbind,lapply(c("training","validation","evaluation"),function(n)readm(paste0(n,".csv"))))
id <- readm("edges.csv")$Edge
ts <- unique(tab$timestamp)
stopifnot(identical(tab$edge,rep(id,length(ts))),identical(tab$timestamp,rep(ts,each=24)))
A <- as.matrix(readm("A.csv",header=FALSE));dimnames(A) <- list(id,id)
mat <- function(x) matrix(x,ncol=24,byrow=TRUE,dimnames=list(NULL,id))
Y <- mat(tab$observed)
tr <- which(ts<starts[block]);va <- which(ts>="2026-07-16" & ts<"2026-08");te <- which(ts>=starts[block] & ts<if(block==1) "2026-09" else starts[block+1])
X <- do.call(cbind,lapply(lags,function(k) {
  z <- log1p(mat(tab[[paste0("lag_",k)]]))
  sweep(sweep(z,2,colMeans(z[tr,]),"-"),2,pmax(apply(z[tr,],2,sd),1e-8),"/")
}))
Q <- model.matrix(~factor(substr(ts,12,13))+factor(format(as.Date(ts),"%u")))[,-1]
graph <- gls_graph(data.frame(name=id),A)
iters <- if(smoke) 20L else 50000L
ctrl <- gls_control("quick",n_iter=iters,burn_mcmc=iters%/%2L,n_chains=10L,thin=1L,
  parallel_chains=TRUE,seed=20260904L,fixed_tau=NULL,affinity_model="graph_laplace",
  discount_update="collapsed",predictive_draws=if(smoke) 10L else 450L)
pairs <- gls_all_pairs(graph,ctrl,lags=lags)
pairs <- subset(pairs,source==target | A[cbind(target,source)]>0)
pairs$predictor <- as.integer(pairs$source+(match(pairs$lag,lags)-1L)*ncol(Y))
aff <- bdynets:::.gls_study_make_graph_laplace_feature(graph,pairs,ctrl$graph_laplace_rho0)
means <- pmax(colMeans(Y[tr,]),0.5/length(tr))
cp <- bdynets:::.gls_checkpoint_directory("checkpoint",100L)
lock <- bdynets:::.gls_checkpoint_lock(file.path(cp,"run.lock"))
store <- bdynets:::.gls_checkpoint_store(cp,NULL,100L,100L,file.exists(file.path(cp,"run.rds")),
 list(Y=Y[tr,],X=X[tr,],Q=Q[tr,],pairs=pairs,control=ctrl))
fit <- bdynets:::fit_general_gls(Y[tr,],X[tr,],Q[tr,],pairs,means,0,ctrl,
  draw_store=store,affinity_features=aff,max_workers=10L)
fit$X <- X; fit$Y <- Y; fit$covariates <- Q; fit$train_rows <- tr; fit$signal <- 0; fit$control <- ctrl
fit$label <- "summer"; class(fit) <- c("gls_general_fit","list")
# Late-July selection in the matched six-lag pilot chose the continuous endpoint.
mu <- apply(predict(fit,rows=te,d=rep(1,nrow(pairs)),label="summer")$lambda,1:2,mean)
colnames(mu)<-id
write.csv(data.frame(timestamp=ts[te],mu),sprintf("%s-glss-%d.csv",arm,block),row.names=FALSE)

if(arm=="no_recent" && block==1L){
  open_loop <- bdynets:::predict_general_gls
  environment(open_loop) <- list2env(list(forecast_factor_step=function(beta,ref,discount,evolution,H,base,y,rn,reference_backend){
    W <- if(evolution=="unit") 1 else (1/discount-1)*ref$C
    next_beta <- beta+rnorm(length(beta),sd=sqrt(W))
    if(evolution!="unit") ref$C <- ref$C+W
    list(eta=base+as.numeric(H%*%next_beta),beta=next_beta,ref=ref)
  }),parent=environment(open_loop))
  p <- open_loop(fit,X,Q,Y,te,d=rep(1,nrow(pairs)),label="summer",signal=0,cfg=ctrl)
  open_mu <- apply(p$lambda,1:2,mean); colnames(open_mu)<-id
  write.csv(data.frame(timestamp=ts[te],open_mu),"open-loop.csv",row.names=FALSE)
}

chain <- bdynets:::.gls_general_chain_ids(fit)
stopifnot(length(unique(chain))==10L,all(table(chain)==iters%/%2L))
trace <- bdynets:::.gls_general_draw_fields(fit,seq_along(chain),c("tau","network_rms"))
diag <- do.call(rbind,lapply(names(trace)[names(trace)%in%c("tau","network_rms")],function(nm) {
  mat <- do.call(cbind,split(trace[[nm]],chain))
  data.frame(quantity=nm,rhat=posterior::rhat(mat),bulk_ess=posterior::ess_bulk(mat))
}))
stopifnot(nrow(diag)==2L)
write.csv(diag,"GLSS-diagnostics.csv",row.names=FALSE)
filelock::unlock(lock)
