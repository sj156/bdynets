# Explicit PSOCK chain workers give the same sampler and seed on Windows/Linux.
s2_signal_fit <- function(simulation, design, control, draw_dir, chunk_size) {
  ns <- asNamespace("bdynets")
  split <- ns$.gls_study_split(control)
  scaler <- ns$.gls_study_standardize_from_train(simulation$X_raw, split$train)
  X <- scaler$X
  Q <- ns$.gls_study_fourier_design(control$n_total, control$season_period, control$fitted_fourier_order)
  directory <- dirname(draw_dir)
  path <- file.path(directory, "draw_store.rds")
  if (file.exists(path)) store <- readRDS(path) else {
    store <- ns$.gls_prepare_draw_store(draw_dir, chunk_size)
    s2_save(store, path)
  }
  worker <- function(id, Y, lags, Q, pairs, features, means, signal, cfg, store, folder) {
    done <- file.path(folder, sprintf("chain_%d.rds", id))
    if (file.exists(done)) return(readRDS(done))
    incomplete <- file.path(store$path, sprintf("chain-%04d", id))
    if (dir.exists(incomplete) && !file.rename(incomplete,
        tempfile(paste0("incomplete-", id, "-"), tmpdir = store$path)))
      stop("Cannot preserve incomplete chain: ", incomplete)
    kernel <- getFromNamespace(".gls_study_fit_chain", "bdynets")
    result <- kernel(Y, lags, Q, pairs, features, means, signal, id, cfg, draw_store = store)
    bdynets::bdynets_atomic_write(done, function(tmp) saveRDS(result, tmp))
    result
  }
  environment(worker) <- asNamespace("utils")
  limit <- min(control$n_chains, as.integer(Sys.getenv("GLS_GRID_WORKERS_PER_RUN", as.character(control$n_chains))))
  cluster <- parallel::makePSOCKcluster(limit, outfile = file.path(directory, "chains.log"))
  on.exit(parallel::stopCluster(cluster))
  parallel::clusterCall(cluster, function(paths) { .libPaths(paths); NULL }, .libPaths())
  tr <- split$train
  chains <- parallel::parLapply(cluster, seq_len(control$n_chains), worker,
    Y = simulation$Y[tr, , drop = FALSE], lags = X[tr, , drop = FALSE], Q = Q[tr, , drop = FALSE],
    pairs = design$pairs, features = design$affinity_features, means = simulation$means,
    signal = simulation$signal, cfg = control, store = store, folder = directory)
  ns$.gls_check_chains(chains, seq_len(control$n_chains))
  if (identical(control$baseline_pooling,"adaptive") && ncol(Q)) {
    for (chain in chains) {
      chunk <- readRDS(file.path(store$path,chain$draw_chunks$files[1L]))
      gamma <- chunk$draws$gamma
      if (ncol(chunk$draws$baseline_global_scale) != 1L + ncol(Q) ||
          !all(vapply(seq_len(dim(gamma)[3L]),function(j)
          any(gamma[,,j] != gamma[,1L,j]),logical(1)))) stop("Expected hierarchical series-specific calendar slopes.")
    }
  }
  structure(list(label = "GLS", pairs = design$pairs, Fg = design$affinity_features,
    chains = chains, draw_store = store, Y = simulation$Y, X = X, covariates = Q,
    train_rows = tr, split = split, scaler = scaler[c("center", "scale")],
    graph = design$graph, control = control, signal = simulation$signal),
    class = c("gls_study_fit", "list"))
}
