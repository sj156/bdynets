rolling_half_split <- function(n, validation_fraction = 0.2) {
  if (length(n) != 1L || !is.finite(n) || n != floor(n) || n < 1)
    stop("n must be a positive integer.")
  if (length(validation_fraction) != 1L || !is.finite(validation_fraction) ||
      validation_fraction <= 0 || validation_fraction >= 1)
    stop("validation_fraction must lie between zero and one.")
  half <- n %/% 2L
  n_train <- half - max(1L, floor(validation_fraction * half))
  if (n_train < 3L) stop("Too few training observations.")
  train <- seq_len(n_train)
  validation <- seq.int(n_train + 1L, half)
  test <- seq.int(half + 1L, n)
  list(train = train, validation = validation, test = test)
}

# Chronological training/validation followed by one common rolling test block.
gls_rolling_comparison <- function(Y, graph, covariates = NULL,
    methods = c("gls", "pooled-pnar", "pnar1", "pnar2", "poisson-lasso",
                "sa-pgss", "stgcn", "graph-wavenet"),
    validation_fraction = 0.2, control = gls_control(nb_size_prior = c(median = 200, log_sd = 1.5)), seed = 1L,
    neural_profile = c("full", "smoke"), sa_options = list(),
    lasso_options = list()) {
  Y <- .validate_count_matrix(Y)
  graph <- .validate_gls_graph(graph)
  if (nrow(graph$A) != ncol(Y)) stop("Graph must match the count columns.")
  n <- nrow(Y)
  if (is.null(covariates)) covariates <- matrix(numeric(), n, 0L)
  if (!is.matrix(covariates) || !is.numeric(covariates) ||
      nrow(covariates) != n || any(!is.finite(covariates)))
    stop("Supply a finite covariate matrix with one row per time.")
  available <- c("gls", "pooled-pnar", "pnar1", "pnar2", "poisson-lasso",
                 "sa-pgss", "stgcn", "graph-wavenet")
  if (!length(methods) || anyDuplicated(methods) || !all(methods %in% available))
    stop("Select distinct supported methods: ", paste(available, collapse = ", "))
  split <- rolling_half_split(n, validation_fraction)
  train <- split$train
  validation <- split$validation
  test <- split$test
  neural_profile <- match.arg(neural_profile)
  if (any(methods %in% c("stgcn", "graph-wavenet"))) {
    if (length(train) <= 12L) stop("Neural models require more than 12 training rows.")
    if (!requireNamespace("torch", quietly = TRUE) || !torch::torch_is_installed())
      stop("Install R torch and LibTorch to run the neural competitors.")
  }
  truth <- Y[test, , drop = FALSE]
  pnar <- function(order, pooled = FALSE)
    gls_pnar_forecast(Y, graph, covariates, train, test, order, pooled)
  forecasts <- list()
  scores <- list()
  for (method in methods) {
    forecast <- switch(method,
      gls = {
        fit <- gls_fit_general(Y, graph, covariates, train_rows = train, control = control)
        draws <- stats::predict(fit, rows = test, conditioning_rows = validation)
        gls_count_mixture_forecast(draws$lambda, truth, draws$nb_size, draws$y)
      },
      `pooled-pnar` = pnar(1L, TRUE),
      pnar1 = pnar(1L),
      pnar2 = pnar(2L),
      `sa-pgss` = do.call(gls_sa_pgss, c(list(Y = Y, train = train,
        validation = validation, test = test, seed = seed), sa_options)),
      `poisson-lasso` = {
        X <- gls_lag_predictors(Y, train)$X
        fit <- do.call(gls_poisson_lasso_fit, c(list(Y = Y, X = X,
          covariates = covariates, train_rows = train), lasso_options))
        predict_rows <- function(rows, index)
          stats::predict(fit, X[rows, , drop = FALSE],
                         covariates[rows, , drop = FALSE], index)
        loss <- vapply(seq_along(fit$penalties), function(index)
          -mean(stats::dpois(Y[validation, , drop = FALSE],
                 predict_rows(validation, index), log = TRUE)), numeric(1))
        best <- which.min(loss)
        list(mean = predict_rows(test, best), penalty = fit$penalties[best])
      },
      gls_neural_forecast(method, list(Y = Y, graph = graph,
        covariates = covariates, split = split), neural_profile, seed)
    )
    if (is.null(forecast$logprob))
      forecast <- utils::modifyList(forecast, poisson_count_forecast(truth, forecast$mean))
    scores[[method]] <- score_count_forecast(truth, forecast)
    forecasts[[method]] <- forecast
  }
  list(split = split, metrics = data.frame(method = methods, do.call(rbind, scores),
       row.names = NULL), forecasts = forecasts)
}
