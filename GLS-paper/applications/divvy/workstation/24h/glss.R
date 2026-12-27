args <- commandArgs(TRUE)
root <- normalizePath(args[1])
source(file.path(root,"24h/data.R"))

library(bdynets)
smoke <- args[3]=="smoke"
lags <- divvy_lags
id <- ids
tr <- train_for(blocks[[1]])
te <- unlist(blocks)
X <- do.call(cbind,lapply(lags,function(k) divvy_log_history(Yall[origin-(k-1L),],tr)))
Q <- model.matrix(~factor(substr(ts,12,13))+factor(format(as.Date(ts),"%u")))[,-1]
dimnames(A) <- list(ids,ids)
graph <- gls_graph(data.frame(name=id),A)
iters <- if (smoke) 20L else 50000L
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
  draw_store=store,affinity_features=aff,max_workers=as.integer(args[4]))
fit$X <- X; fit$Y <- Y; fit$covariates <- Q; fit$train_rows <- tr; fit$signal <- 0; fit$control <- ctrl
fit$label <- "summer"; class(fit) <- c("gls_general_fit","list")
if (ctrl$selection=="amplitude") write.csv(bdynets::gls_screen(fit),"amplitude-screen.csv",row.names=FALSE)
if (adaptive) {
  fit$graph <- graph
  fit$means <- means
  fit$lags <- sort(unique(pairs$lag))
  bdynets::bdynets_atomic_write("fit.rds", function(path) saveRDS(fit,path))
}
indices <- bdynets:::.gls_general_draw_indices(bdynets:::.gls_general_chain_ids(fit),ctrl$predictive_draws,917L)
v <- bdynets:::.gls_general_draw_view(fit,indices,bdynets:::.gls_general_prediction_fields)
rates <- array(NA_real_,c(length(te),24,length(indices)))
set.seed(917)
for (s in seq_along(indices)) {
  beta <- v$final_beta[s,]
  ref <- bdynets:::stored_reference(v,s)
  discount <- bdynets:::stored_discount(v,s)
  evolution <- bdynets:::stored_evolution(v)
  loading <- matrix(v$L[s,,],nrow(pairs),length(beta))
  design <- bdynets:::.gls_general_prediction_design(X,Q,pairs,v$alpha[s,],v$gamma[s,,],
                                                       v$B[s,],loading,rep(1,nrow(pairs)))
  last <- max(tr)
  for (i in seq_along(te)) {
    t <- te[i]
    cutoff <- findInterval(origin[t],target)
    stopifnot(last<=cutoff,cutoff<t)
    while(last<cutoff) {
      last <- last+1L
      h <- matrix(design$H[last,,],24,length(beta))
      step <- bdynets:::forecast_factor_step(beta,ref,discount,evolution,h,design$base[last,],
             Y[last,],if (is.null(v$nb_size)) bdynets:::r_nb_from_previous(Y[last-1L,],ctrl) else v$nb_size[s],
             ctrl$reference_backend)
      beta <- step$beta
      ref <- step$ref
    }
    # Marginalize Gaussian random-walk innovations across unobserved workday slots.
    steps <- t-cutoff
    variance <- if(evolution=="unit") steps else ref$C*expm1(-steps*log(discount))
    future <- beta+rnorm(length(beta),sd=sqrt(variance))
    eta <- design$base[t,]+matrix(design$H[t,,],24,length(beta)) %*% future
    rates[i,,s] <- exp(pmax(-15,pmin(12,eta)))
  }
}
obs <- Y[te,]
pred <- bdynets::gls_count_mixture_forecast(rates,obs,nb_size=v$nb_size)
mu <- pred$mean
colnames(mu) <- ids
write.csv(data.frame(timestamp=ts[te],mu),"august-forecasts.csv",row.names=FALSE)
saveRDS(list(timestamp=ts[te],ids=ids,lower=pred$lower,upper=pred$upper,
             logprob=pred$logprob),"GLSS-distribution.rds")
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
