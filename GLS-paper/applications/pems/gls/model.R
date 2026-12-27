# One isolated process per fit. The archived workstation library has a different API.
args <- commandArgs(TRUE)
out <- args[1]
model <- match.arg(args[2],c("gls","adaptive_gls"))
workers <- as.integer(args[3])
here <- args[4]
chains <- as.integer(args[5])
stopifnot(chains >= 2L, workers >= 1L, workers <= chains)
library(bdynets)
source(file.path(here,"gls/baseline.R"))
source(file.path(here,"workstation/scripts/evaluation.R"))

run_model <- function() {
  panel <- readRDS(file.path(out,"data.rds"))
  plan <- panel$config
  x <- panel$workday
  source(file.path(here,"../results.R"),local=TRUE)
  dest <- fit_path(out,model)
  adaptive <- model=="adaptive_gls"
  settings <- list(profile="quick", backend="cpp", selection=bdynets:::.gls_launcher_selection(), nb_size_prior=bdynets:::.gls_launcher_prior(), dss_weight="fisher", n_iter=plan$iterations, burn_mcmc=plan$burn, n_chains=chains,
    parallel_chains=TRUE, thin=1L, seed=panel$seed, initial_loading_sd=if (adaptive) .0025 else .05,
    progress_every=100L, fixed_tau=NULL, affinity_model="graph_laplace",
    discount_grid=(2:9)/10, state_block_substeps=if (adaptive) 2L else 1L,
    predictive_draws=plan$draws)
  if (adaptive) settings <- c(settings,list(
    discount_update="collapsed", global_scale_interweave=TRUE, global_scale_transport=TRUE,
    interweave_steps=2L, factor_shift=TRUE, local_scale_transport=TRUE, static_pcn_initial_step=.25,
    static_target_block_size=ceiling(ncol(x$Y)/6)))
  cfg <- do.call(gls_control,settings)
  stopifnot(cfg$hybrid_sampler, cfg$initialization=="baseline", cfg$factor_dim==1L)
  Y <- x$Y
  colnames(Y) <- x$series_labels
  Q <- x$covariates
  colnames(Q) <- paste0("calendar", seq_len(ncol(Q)))
  tr <- x$split$train
  post <- c(x$split$validation,x$split$test)
  engine <- asNamespace("bdynets")
  if (adaptive) {
    engine <- pems_sampler(Y,Q,tr,panel$history$recent,x$pairs,dest)
    Q <- cbind(Q,time=seq_len(nrow(Y)))
  }
  graph <- gls_graph(data.frame(name=colnames(Y)),x$graph$A)
  cp <- file.path(dest,"checkpoints")
  fit <- engine$gls_fit_general(Y,graph,Q,tr,pairs=x$pairs,control=cfg,max_workers=workers,
    lag_counts=list("1"=x$lag1_counts,"480"=x$lag480_counts),
    checkpoint_dir=cp,checkpoint_every=min(100L,plan$burn),chunk_size=100L,
    resume=file.exists(file.path(cp,"run.rds")))
  stopifnot(all(fit$pairs$predictor==x$pairs$source+(x$pairs$lag==480L)*ncol(Y)))
  atomic_rds(fit,file.path(dest,"fit.rds"))
  if (cfg$selection=="amplitude") bdynets::bdynets_atomic_write(file.path(dest,"amplitude-screen.csv"),
    function(path) write.csv(bdynets::gls_screen(fit),path,row.names=FALSE))

  cid <- bdynets:::.gls_general_chain_ids(fit)
  # The trace stack and diagnostic matrix both follow the chain-major draw order.
  stopifnot(identical(as.integer(cid),rep(seq_len(chains),each=plan$iterations-plan$burn)))
  dr <- gls_read_general_draws(fit,c("tau","chi","network_rms","discount", if (!is.null(cfg$nb_size_prior)) "nb_size"))
  dm <- cbind(tau=dr$tau,graph=dr$chi,network_rms=dr$network_rms,discount=dr$discount)
  stopifnot(identical(dr$chain_id,cid))
  if (!is.null(cfg$nb_size_prior)) {
    stopifnot(length(dr$nb_size)==length(cid),all(is.finite(dr$nb_size)),all(dr$nb_size>0))
    dm <- cbind(dm,nb_size=dr$nb_size)
  }
  if (adaptive) {
    retained <- seq.int(plan$burn+1L,plan$iterations)
    traces <- do.call(rbind,lapply(seq_len(chains),function(i)
      readRDS(file.path(dest,paste0("trace-",i,".rds")))[retained,,drop=FALSE]))
    dm <- cbind(dm,traces[,setdiff(colnames(traces),"joint_accepted"),drop=FALSE])
    # Check sampled slopes against the actual stored coefficients in each chain.
    ix <- as.integer(tapply(seq_along(cid),cid,tail,1L))
    gamma <- bdynets:::.gls_general_draw_view(fit,ix,"gamma")$gamma
    stopifnot(all(gamma[,,ncol(Q)]==traces[ix,"rho"]))
    for (j in seq_len(ncol(Q)-1L)) stopifnot(any(gamma[,,j]!=gamma[,1L,j]))
    rates <- do.call(rbind,lapply(seq_len(chains),function(i) {
      ch <- fit$chains[[i]]
      t <- ch$coefficient_trace[retained,]
      data.frame(chain=i,joint=sum(traces[cid==i,"joint_accepted"])/(nrow(t)*cfg$state_block_substeps),
                 detector=sum(t$accepted)/sum(t$proposed),pcn=ch$static_pcn_final_step,
                 shift_all=ch$factor_shift_acceptance)
    }))
    atomic_csv(rates,file.path(dest,"acceptance.csv"))
    print(rates,row.names=FALSE)
    if (any(rates$joint==0 | rates$detector==0)) warning("Frozen adaptive proposal block.")
  }
  diagnostics <- do.call(rbind,lapply(colnames(dm),function(nm) {
    z <- matrix(dm[,nm],ncol=chains)
    data.frame(model=model,parameter=nm,mean=mean(z),sd=sd(z),
      rhat=posterior::rhat(z),ess=posterior::ess_bulk(z),
      ess_tail=posterior::ess_tail(z),q025=unname(quantile(z,.025)),q975=unname(quantile(z,.975)),
      frozen_chains=sum(apply(z,2,function(v) diff(range(v)) < 1e-10)))
  }))
  atomic_csv(diagnostics,file.path(dest,"diagnostics.csv"))
  print(diagnostics,row.names=FALSE)
  # Match the pilot's draw selection and forecast RNG label for both fits.
  fc <- engine$predict_general_gls(fit,fit$X,fit$covariates,fit$Y,post,integer(),NULL,
                                   "formal",fit$signal,cfg)
  fc$rows <- post
  if (!is.null(cfg$nb_size_prior)) stopifnot(length(fc$nb_size)==dim(fc$lambda)[3L])
  fc$label <- model
  z <- gls_forecast_summary(fc,Y,level=.95,quantile_type=1L)
  idx <- cbind(z$row,z$series)
  z$observed <- x$Y_raw[idx]
  z$valid <- x$quality_mask[idx]
  z$timestamp <- x$time_labels[z$row]
  z$period <- ifelse(z$row %in% x$split$test,"test","validation")
  stopifnot(all(is.finite(z$log_score[z$valid])),all(is.finite(z$mean_intensity)),
            sum(z$valid & z$period=="test")==plan$cells)
  atomic_csv(z,file.path(dest,"predictions.csv"))
}
run_model()
