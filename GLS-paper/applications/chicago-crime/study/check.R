#!/usr/bin/env Rscript
# From the repository root after setup. This check is self-contained.
# It uses tiny chains in a temporary folder and never reads a study fit.
library(bdynets)
here <- file.path("GLS-paper","applications","chicago-crime")
source(file.path(here,"study","design.R"))
source(file.path(here,"study","projection.R"))
local({
  root <- tempfile("Chicago restart ")
  dir.create(root)
  on.exit(unlink(root,recursive=TRUE))
  panel <- chicago_panel(here,root,chicago_settings("smoke"))
  source(file.path(here,"gls/baseline.R"),local=TRUE)
  # A short restart test with the actual 552-group design. Fix the same
  # starting state and compare every retained prediction parameter.
  raw <- panel$raw
  k <- ncol(raw)
  tr <- 1:36
  Y <- raw[13:72,]
  idx <- 13:72
  Q0 <- cbind(trend=(idx-30)/18,sin12=sin(2*pi*idx/12),cos12=cos(2*pi*idx/12))
  Q <- cbind(Q0,time=1:60)
  recent <- panel$recent
  graph <- gls_graph(data.frame(name=colnames(Y)),panel$A)
  ij <- which(panel$A>0|diag(k)==1,arr.ind=TRUE)
  P <- do.call(rbind,lapply(1:2,function(h)
    data.frame(target=ij[,1],source=ij[,2],lag=h,affinity=1)))
  P <- P[order(P$lag,P$target,P$source),]
  cfg <- gls_control("quick",backend="cpp", selection=bdynets:::.gls_launcher_selection(), nb_size_prior=bdynets:::.gls_launcher_prior(), dss_weight="fisher",n_iter=12L,burn_mcmc=6L,thin=1L,n_chains=1L,
    parallel_chains=FALSE,seed=20261212L,progress_every=0L,fixed_tau=NULL,
    affinity_model="graph_laplace",discount_update="conditional",
    discount_grid=c(.9,.95,.98,.995),state_block_substeps=1L,predictive_draws=4L)
  atomic <- function(obj,path) store_rds(obj,path)
  go <- function(name,interrupt=FALSE,resume=FALSE) {
    folder <- file.path(root,name)
    dir.create(folder,showWarnings=FALSE)
    engine <- make_sampler("adaptive_gls",cfg,folder)
    if (interrupt) engine$.gls_commit_chain <- function(record,dir) {
      bdynets:::.gls_commit_chain(record,dir)
      if (record$iteration==8L) stop("planned interruption")
    }
    fit <- engine$gls_fit_general(Y,graph,Q,tr,pre_history=raw[11:12,],pairs=P,control=cfg,
      checkpoint_dir=file.path(folder,"checkpoint"),checkpoint_every=4L,chunk_size=3L,resume=resume)
    fit$X[,colSums(abs(fit$X[tr,]))==0] <- 0
    list(fit=fit,env=engine)
  }
  direct <- go("direct")
  error <- tryCatch(go("resume",TRUE),error=conditionMessage)
  stopifnot(identical(error,"planned interruption"))
  resumed <- go("resume",resume=TRUE)
  fields <- c("B","L","alpha","gamma","beta_path","discount","tau","chi","network_rms",if (!is.null(direct$fit$control$nb_size_prior)) "nb_size")
  get_trace <- function(name) readRDS(file.path(root,name,"trace-1.rds"))
  stopifnot(identical(gls_read_general_draws(direct$fit,fields),
                      gls_read_general_draws(resumed$fit,fields)),
            identical(get_trace("direct"),get_trace("resume")))
  fit <- direct$fit
  ids <- c(37,49,60)
  gamma <- cbind(matrix(0,k,3L),.4)
  offset <- direct$env$baseline_general(rep(.5,k),gamma,Q[ids,])
  stopifnot(max(abs(offset-.5-.4*recent[ids,]))<1e-10)
  predict <- function(y,d) direct$env$predict_general_gls(fit,fit$X,Q,y,37:60,
    integer(),d,"formal",fit$signal,cfg)$lambda
  orig <- predict(Y,NULL)
  stopifnot(identical(orig,predict(Y,rep(1,nrow(P)))))
  # Compare the first draw up through the perturbed forecast origin. Later
  # observations can affect how many variates the filter consumes afterwards.
  altered <- Y
  altered[49:60,] <- altered[49:60,]+10
  stopifnot(identical(orig[1:13,,1],predict(altered,NULL)[1:13,,1]))
  message("Chicago restart, adaptive history, all-one projection and timing checks passed.")
})
