study_function <- function(name) getFromNamespace(name, "bdynets")

write_result <- function(object, path) {
  temporary <- tempfile(".pending-", tmpdir = dirname(path))
  on.exit(unlink(temporary))
  saveRDS(object, temporary, compress = FALSE)
  if (file.exists(path) || !file.rename(temporary, path))
    stop("Could not publish result: ", path)
}

fit_panel <- function(input, cfg, features, pairs, directory, adapter) {
  Y <- input$Y
  tr <- input$split$train
  previous <- input$pre_history[nrow(input$pre_history), , drop = FALSE]
  raw <- log1p(rbind(previous, Y[-nrow(Y), , drop = FALSE]))
  standardized <- study_function(".gls_study_standardize_from_train")(raw, tr)
  X <- standardized$X
  Q <- input$covariates
  means <- pmax(colMeans(Y[tr, , drop = FALSE]), 0.5 / length(tr))
  store_file <- file.path(directory, "draw_store.rds")
  if (file.exists(store_file)) store <- readRDS(store_file) else {
    store <- study_function(".gls_prepare_draw_store")(file.path(directory, "draws"), 100L)
    write_result(store, store_file)
  }
  # Explicit workers preserve chain identities on Windows, where the package's
  # grid launcher normally runs chains serially. Workers receive training rows only.
  workers <- min(cfg$n_chains, as.integer(Sys.getenv("GLS_GRID_WORKERS_PER_RUN", cfg$n_chains)))
  cl <- parallel::makePSOCKcluster(workers, outfile = file.path(directory, "chains.log"))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl, function(paths) { .libPaths(paths); NULL }, .libPaths())
  worker <- function(id, Y, lags, Q, pairs, features, means, cfg, store, adapter, directory, save_chain) {
    completed <- file.path(directory, sprintf("chain_%d.rds", id))
    if (file.exists(completed)) return(readRDS(completed))
    chain_dir <- file.path(store$path, sprintf("chain-%04d", id))
    if (dir.exists(chain_dir) &&
        !file.rename(chain_dir, tempfile(paste0("incomplete-", id, "-"), tmpdir = store$path)))
      stop("Could not retain partial chain directory: ", chain_dir)
    kernel <- getFromNamespace(".gls_study_fit_chain", "bdynets")
    if (!is.null(adapter)) {
      local_code <- new.env(parent = globalenv())
      sys.source(adapter, envir = local_code)
      kernel <- local_code$grid_study_chain_kernel()
    }
    res <- kernel(Y, lags, Q, pairs, features, means, 0, id, cfg, store)
    res$worker_pid <- Sys.getpid()
    save_chain(res, completed)
    res
  }
  environment(worker) <- asNamespace("utils")
  chains <- parallel::parLapply(cl, seq_len(cfg$n_chains), worker,
    Y = Y[tr, , drop = FALSE], lags = X[tr, , drop = FALSE], Q = Q[tr, , drop = FALSE],
    pairs = pairs, features = features, means = means, cfg = cfg, store = store, adapter = adapter,
    directory = directory, save_chain = write_result)
  study_function(".gls_check_chains")(chains, seq_len(cfg$n_chains))
  structure(list(label = "GLS", pairs = pairs, Fg = features, chains = chains,
    draw_store = store, Y = Y, X = X, covariates = Q, train_rows = tr,
    split = input$split, scaler = standardized[c("center", "scale")],
    graph = input$graph, control = cfg, signal = 0),
    class = c("gls_study_fit", "list"))
}
