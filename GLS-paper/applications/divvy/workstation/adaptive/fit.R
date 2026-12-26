# The frozen Divvy analysis has a four-point discount grid and a collapsed
# discount update. Keep its nonhybrid sweep when changing the baseline prior.
divvy_adaptive_control <- function(ctrl) {
  stopifnot(exists(".gls_study_collapsed_step", asNamespace("bdynets"), inherits=FALSE))
  ctrl$baseline_pooling <- "adaptive"
  ctrl$discount_grid <- c(.9, .95, .98, .995)
  ctrl$discount_prior <- rep(.25, 4L)
  ctrl$hybrid_sampler <- FALSE
  bdynets:::.validate_gls_control(ctrl)
}

divvy_fit_ten_chains <- function(Y, X, Q, pairs, means, signal, cfg, draw_store,
                                 affinity_features, max_workers) {
  stopifnot(cfg$n_chains == 10L, cfg$parallel_chains, max_workers == 10L)
  start <- proc.time()[["elapsed"]]
  ids <- seq_len(cfg$n_chains)
  # Explicitly run one chain per process. Automatic physical-core detection
  # can report NA even when the caller supplied a ten-worker allocation.
  if (.Platform$OS.type == "windows") {
    chains <- bdynets:::fit_general_chains_psock(ids, 10L, Y, X, Q, pairs, means,
      signal, cfg, draw_store, affinity_features)
  } else {
    chains <- parallel::mclapply(ids, function(id) bdynets:::fit_general_chain(
      Y, X, Q, pairs, means, id, signal, cfg, draw_store, affinity_features),
      mc.cores=10L, mc.preschedule=FALSE, mc.set.seed=FALSE)
  }
  bdynets:::.gls_check_chains(chains, ids)
  pids <- vapply(chains, `[[`, integer(1), "worker_pid")
  stopifnot(length(unique(pids)) == 10L)
  write.csv(data.frame(chain=ids, sampler_pid=pids), "chain-workers.csv", row.names=FALSE)
  list(label="Divvy GLS", pairs=pairs, chains=chains, draw_store=draw_store,
       elapsed=proc.time()[["elapsed"]]-start)
}

divvy_adaptive_diagnostics <- function(fit, chain) {
  fields <- c("tau","network_rms","discount","chi","baseline_center","baseline_global_scale","alpha","gamma")
  if (!is.null(fit$control$nb_size_prior)) fields <- c(fields,"nb_size")
  draws <- bdynets:::.gls_general_draw_fields(fit,seq_along(chain),fields)
  columns <- do.call(cbind,lapply(names(draws),function(field) {
    # Keep one row per draw, including draw x route x slope arrays.
    x <- draws[[field]]
    stopifnot(NROW(x) == length(chain))
    value <- matrix(x, nrow=length(chain))
    label <- if (ncol(value)==1L) field else paste(field,seq_len(ncol(value)),sep="_")
    colnames(value) <- label
    value
  }))
  result <- do.call(rbind,lapply(seq_len(ncol(columns)),function(j) {
    trace <- do.call(cbind,split(columns[,j],chain))
    data.frame(quantity=colnames(columns)[j],rhat=posterior::rhat(trace),
               bulk_ess=posterior::ess_bulk(trace),tail_ess=posterior::ess_tail(trace))
  }))
  dc <- split(draws$discount,chain)
  result$changes <- result$occupancy <- NA_character_
  result$changes[result$quantity=="discount"] <- paste(vapply(dc,function(z)sum(diff(z)!=0),integer(1)),collapse="|")
  result$occupancy[result$quantity=="discount"] <- paste(vapply(dc,function(z)
    paste(names(table(z)),as.integer(table(z)),sep="=",collapse=","),""),collapse="|")
  write.csv(result,"GLSS-diagnostics.csv",row.names=FALSE)
}
