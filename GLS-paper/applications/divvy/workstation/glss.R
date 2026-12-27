library(bdynets)
args <- commandArgs(TRUE)
root <- normalizePath(args[1]); arm <- args[2]; smoke <- args[3]=="smoke"

source(file.path(root,"design.R"))
starts <- divvy_refits
lags <- divvy_lags
annual <- arm == "annual"
if (annual) {
  source(file.path(root,"annual-data.R"))
  data <- divvy_annual_data(root)
  ts <- data$times
  Y <- data$Y
  X <- data$X
  A <- data$A
  id <- data$edges$Edge
  tr <- seq_along(ts)
} else {
  zip <- file.path(root,"divvy-summer-common-inputs.zip")
  readm <- function(n,...) read.csv(unz(zip,n),...)
  tab <- do.call(rbind,lapply(c("training","validation","evaluation"),function(n)readm(paste0(n,".csv"))))
  id <- readm("edges.csv")$Edge
  ts <- unique(tab$timestamp)
  stopifnot(identical(tab$edge,rep(id,length(ts))),identical(tab$timestamp,rep(ts,each=24)))
  A <- as.matrix(readm("A.csv",header=FALSE));dimnames(A) <- list(id,id)
  mat <- function(x) matrix(x,ncol=24,byrow=TRUE,dimnames=list(NULL,id))
  Y <- mat(tab$observed)
  tr <- which(ts<starts[1]);va <- which(ts>="2026-07-16" & ts<"2026-08");te <- which(ts>=starts[1] & ts<"2026-09")
  X <- do.call(cbind,lapply(lags,function(k) {
    divvy_log_history(mat(tab[[paste0("lag_",k)]]), tr)
  }))
}
Q <- model.matrix(~factor(substr(ts,12,13))+factor(format(as.Date(ts),"%u")))[,-1]
if (annual) {
  phase <- 2*pi*as.numeric(as.Date(ts)-as.Date("2025-11-01"))/365
  Q <- cbind(Q,annual_sine=sin(phase),annual_cosine=cos(phase))
}
dimnames(A) <- list(id,id)
graph <- gls_graph(data.frame(name=id),A)
iters <- if(smoke) 20L else 50000L
ctrl <- gls_control("quick",backend="cpp", selection=bdynets:::.gls_launcher_selection(), nb_size_prior=bdynets:::.gls_launcher_prior(), dss_weight="fisher",n_iter=iters,burn_mcmc=iters%/%2L,n_chains=10L,thin=1L,
  parallel_chains=TRUE,seed=20260904L,fixed_tau=NULL,affinity_model="graph_laplace",
  discount_update="collapsed",predictive_draws=if(smoke) 10L else 450L)
adaptive <- identical(args[5L], "adaptive")
source(file.path(root,"adaptive","fit.R"))
if (adaptive) ctrl <- divvy_adaptive_control(ctrl)
fit_engine <- if (as.integer(args[4]) == 10L) divvy_fit_ten_chains else bdynets:::fit_general_gls
pairs <- gls_all_pairs(graph,ctrl,lags=lags)
pairs <- subset(pairs,source==target | A[cbind(target,source)]>0)
pairs$predictor <- as.integer(pairs$source+(match(pairs$lag,lags)-1L)*ncol(Y))
aff <- bdynets:::.gls_study_make_graph_laplace_feature(graph,pairs,ctrl$graph_laplace_rho0)
means <- pmax(colMeans(Y[tr,]),0.5/length(tr))
cp <- bdynets:::.gls_checkpoint_directory("checkpoint",100L)
lock <- bdynets:::.gls_checkpoint_lock(file.path(cp,"run.lock"))
store <- bdynets:::.gls_checkpoint_store(cp,NULL,100L,100L,file.exists(file.path(cp,"run.rds")),
 list(Y=Y[tr,],X=X[tr,],Q=Q[tr,],pairs=pairs,control=ctrl))
fit <- fit_engine(Y[tr,],X[tr,],Q[tr,],pairs,means,0,ctrl,
  draw_store=store,affinity_features=aff,max_workers=min(10L,as.integer(args[4])))
fit$X <- X; fit$Y <- Y; fit$covariates <- Q; fit$train_rows <- tr; fit$signal <- 0; fit$control <- ctrl
fit$label <- "summer"; class(fit) <- c("gls_general_fit","list")
if (ctrl$selection=="amplitude") write.csv(bdynets::gls_screen(fit),"amplitude-screen.csv",row.names=FALSE)
if (adaptive) {
  fit$graph <- graph
  fit$means <- means
  fit$lags <- sort(unique(pairs$lag))
  bdynets::bdynets_atomic_write("fit.rds", function(path) saveRDS(fit,path))
}
if (annual) {
  source(file.path(root,"retrospective.R"))
  divvy_case_study(fit,pairs,data$edges,ts,Y,if(smoke) 100L else 450L,data$groups)
} else {
  # Late-July selection in the matched six-lag pilot chose the continuous endpoint.
  prediction <- predict(fit,rows=te,d=rep(1,nrow(pairs)),label="summer")
  pred <- bdynets::gls_count_mixture_forecast(prediction$lambda,Y[te,],nb_size=prediction$nb_size)
  mu <- pred$mean
  saveRDS(list(timestamp=ts[te],ids=id,lower=pred$lower,upper=pred$upper,
               logprob=pred$logprob),"GLSS-distribution.rds")
  colnames(mu)<-id
  write.csv(data.frame(timestamp=ts[te],mu),"august-forecasts.csv",row.names=FALSE)
}

chain <- bdynets:::.gls_general_chain_ids(fit)
stopifnot(length(unique(chain))==10L,all(table(chain)==iters%/%2L))
if (adaptive) {
  divvy_adaptive_diagnostics(fit,chain)
} else {
  trace <- bdynets:::.gls_general_draw_fields(fit,seq_along(chain),c("tau","network_rms",if (!is.null(ctrl$nb_size_prior)) "nb_size"))
  diag <- do.call(rbind,lapply(names(trace)[names(trace)%in%c("tau","network_rms","nb_size")],function(nm) {
    mat <- do.call(cbind,split(trace[[nm]],chain))
    data.frame(quantity=nm,rhat=posterior::rhat(mat),bulk_ess=posterior::ess_bulk(mat))
  }))
  stopifnot(nrow(diag)==2L)
  write.csv(diag,"GLSS-diagnostics.csv",row.names=FALSE)
 }
filelock::unlock(lock)
