# One-step forecasts condition on the observed counts at the preceding 12 times.
.rolling_neural_samples <- function(panel, history = 12L) {
  counts <- panel$Y
  seasonal <- panel$covariates
  split <- panel$split[c("train", "validation", "test")]
  rows <- unlist(split, use.names = FALSE)
  if (!is.matrix(counts) || !is.numeric(counts) || !all(is.finite(counts)) ||
      ncol(counts) == 0L || !identical(as.integer(rows), seq_len(nrow(counts))) ||
      length(split$train) <= history || any(lengths(split) == 0L))
    stop("Neural forecasts need a finite count matrix and chronological training, validation and test blocks.")
  if (is.null(seasonal)) seasonal <- matrix(numeric(), nrow(counts), 0L)
  if (!is.matrix(seasonal) || nrow(seasonal) != nrow(counts) || !all(is.finite(seasonal)))
    stop("Invalid seasonal channels for the neural forecast.")

  training <- counts[split$train, , drop = FALSE]
  center <- colMeans(training)
  scale <- apply(training, 2L, stats::sd)
  scale[!is.finite(scale) | scale < 1e-6] <- 1
  standardized <- sweep(sweep(counts, 2L, center), 2L, scale, "/")
  target <- seq.int(history + 1L, nrow(counts))
  nodes <- ncol(counts)
  x <- array(0, c(length(target), 1L + ncol(seasonal), nodes, history))
  for (k in seq_len(history)) {
    previous <- target - history + k - 1L
    x[, 1L, , k] <- standardized[previous, , drop = FALSE]
    for (j in seq_len(ncol(seasonal))) x[, j + 1L, , k] <- rep(seasonal[previous, j], nodes)
  }
  list(x = x, y = standardized[target, , drop = FALSE], center = center, scale = scale,
       split = lapply(split, function(rows) which(target %in% rows)))
}

gls_neural_forecast <- function(method, panel, profile, seed, dir = NULL) {
  method <- match.arg(method, c("stgcn", "graph-wavenet"))
  settings <- list(history = 12L, batch_size = 64L, max_epochs = if (profile == "smoke") 2L else 180L,
                   patience = 24L, learning_rate = 1e-3, weight_decay = 1e-4, dropout = 0.30,
                   seed = seed, train_end = max(panel$split$train), validation_end = max(panel$split$validation),
                   total = nrow(panel$Y), graph_wavenet_blocks = 4L, graph_wavenet_layers = 2L,
                   graph_wavenet_residual_channels = 32L, graph_wavenet_dilation_channels = 32L,
                   graph_wavenet_skip_channels = 256L, graph_wavenet_end_channels = 512L)
  samples <- .rolling_neural_samples(panel, settings$history)
  # Each panel worker is assigned one CPU. Some LibTorch builds accept this
  # process-wide setting only once, before the first parallel tensor operation.
  if (torch::torch_get_num_threads() != 1L) torch::torch_set_num_threads(1L)
  torch::local_device(torch::torch_device("cpu"))
  torch::local_torch_manual_seed(seed)
  x <- torch::torch_tensor(samples$x, dtype = torch::torch_float())
  y <- torch::torch_tensor(samples$y, dtype = torch::torch_float())
  model <- .rolling_neural_model(method, x$size(2L), panel$graph$A)
  optimizer <- torch::optim_adam(model$parameters, lr = settings$learning_rate,
                                 weight_decay = settings$weight_decay)
  label <- if (method == "stgcn") "STGCN" else "Graph WaveNet"
  if (!is.null(dir)) {
    log <- file(file.path(dir, paste0(method, ".log")), open = "wt")
    on.exit(close(log), add = TRUE)
  }
  batches <- function(ids) split(ids, ceiling(seq_along(ids) / settings$batch_size))
  # Independent minibatch permutations keep case order separate from initialization and dropout.
  train <- samples$split$train
  orders <- torch::with_torch_manual_seed(
    replicate(settings$max_epochs, train[1L + as.integer(torch::torch_randperm(length(train)))],
              simplify = FALSE), seed = seed)
  forward <- function(ids) {
    output <- model(x$index_select(1L, ids))
    output$select(2L, 1L)$select(3L, output$size(4L))
  }
  predict_counts <- function(rows) {
    model$eval()
    predictions <- torch::with_no_grad(lapply(batches(rows), function(ids) {
      as.array(forward(torch::torch_tensor(ids, dtype = torch::torch_long())))
    }))
    z <- do.call(rbind, unname(predictions))
    sweep(sweep(z, 2L, samples$scale, "*"), 2L, samples$center, "+")
  }

  validation <- panel$Y[panel$split$validation, , drop = FALSE]
  best_mae <- Inf
  best_epoch <- 0L
  validation_mae <- numeric(settings$max_epochs)
  for (epoch in seq_len(settings$max_epochs)) {
    model$train()
    for (batch in batches(orders[[epoch]])) {
      ids <- torch::torch_tensor(batch, dtype = torch::torch_long())
      optimizer$zero_grad()
      loss <- torch::nnf_l1_loss(forward(ids), y$index_select(1L, ids))
      loss$backward()
      torch::nn_utils_clip_grad_norm_(model$parameters, max_norm = 5)
      optimizer$step()
    }
    mae <- mean(abs(predict_counts(samples$split$validation) - validation))
    if (!is.finite(mae)) stop(label, " produced nonfinite validation MAE at epoch ", epoch)
    validation_mae[epoch] <- mae
    if (mae < best_mae - 1e-4) {
      best_epoch <- epoch
      best_mae <- mae
      # Include BatchNorm buffers as well as parameters. Training mutates both.
      best_state <- lapply(model$state_dict(), function(value) value$detach()$clone())
    }
    if (!is.null(dir) && (epoch == 1L || epoch %% 10L == 0L))
      writeLines(sprintf("Epoch %d/%d, validation MAE %.6g, best %.6g", epoch, settings$max_epochs, mae, best_mae), log)
    if (epoch - best_epoch >= settings$patience) break
  }
  model$load_state_dict(best_state)
  forecast <- pmax(predict_counts(samples$split$test), 0)
  if (!identical(dim(forecast), c(length(panel$split$test), ncol(panel$Y))) || any(!is.finite(forecast)))
    stop("Invalid one-step count forecasts from ", label)
  commit <- if (method == "stgcn") "4ab75ab69af354d6a0ab86aefa082d389b187127" else "6b162e80c59a1d494809252eca055cff93dc66b1"
  metadata <- list(method = label, upstream_commit = commit, implementation = "R torch",
                   torch_version = as.character(utils::packageVersion("torch")), settings = settings,
                   selected_epoch = best_epoch, validation_mae = best_mae,
                   validation_mae_by_epoch = unname(validation_mae[seq_len(epoch)]),
                   training_loss = "training-standardized count MAE", point_forecast_only = TRUE)
  if (!is.null(dir)) {
    path <- file.path(dir, method)
    utils::write.table(forecast, paste0(path, "-mean.csv"), sep = ",", row.names = FALSE, col.names = FALSE)
    torch::torch_save(best_state, paste0(path, "-weights.pt"))
    jsonlite::write_json(metadata, paste0(path, ".json"), auto_unbox = TRUE, digits = NA, pretty = TRUE)
  }
  c(poisson_count_forecast(panel$Y[panel$split$test,,drop=FALSE], unname(forecast)),
    list(selected_epoch = best_epoch, validation_mae = best_mae, settings = settings))
}
