#' Rolling one-step forecasts for adaptive GLS
#'
#' Forecasts use observed lags through the preceding row. The common level,
#' graph field, and dynamic lag factor are propagated jointly. A rolling
#' approximation refreshes the four most recent latent states using seven
#' sweeps per arrival. Allocation parameters and training transformations
#' stay fixed. The split model refits its total regression on earlier rows
#' as they arrive. It uses the graph and lag factor in the route logits.
#' In matched GLS and RE-GLS, only the lag factor persists. RE-GLS adds
#' independent-over-time graph and common innovations to the log rates
#' and subtracts half their combined variance in likelihoods and draws.
#'
#' @param object A [gls_fit_adaptive()] fit.
#' @param rows Increasing indices after training. Intervening rows update
#'   the filter even when omitted. The default returns all held-out rows,
#'   or the next time if the training period ends at the last observation.
#' @param draws Increasing one-based posterior draw indices, ordered by
#'   chain then sweep. The default uses all draws.
#' @param seed Base forecast seed. Each posterior draw has its own stream.
#' @param next_covariates Known calendar values for one time beyond the
#'   supplied panel, required for that row if the model has covariates.
#' @param next_lag_counts For one time beyond a panel using aligned
#'   lag_counts, a named list by lag of raw count vectors in series order.
#' @param next_history Receiver-specific history vector for a new row,
#'   in series order on the fitted scale.
#' @param max_workers Maximum concurrent chains, defaulting to the cap
#'   used for fitting. Forecasts process each chain's selected draws in
#'   order, using the same random streams across worker counts.
#' @param ... Reserved for future extensions.
#' @return A gls_prediction. The matrix mean averages the conditional
#'   forecast means, integrating over the next Gaussian innovations.
#'   Split predictions use antithetic innovations for mean allocation,
#'   return total_mean, and simulate a shared gamma demand shock per row.
#'   Forecast rows for this model must already have a supplied total design.
#'   Each receiver has an NB marginal given its probability draw. The joint
#'   counts share a total and are not independent NB draws.
#'   Arrays lambda and y hold simulated rates and counts in time by
#'   receiver by draw order. For NB, nb_size stays paired with each draw.
#'   Use [gls_forecast_summary()] to score observed rows.
#' @export
predict.gls_adaptive_fit <- function(object, rows = NULL, draws = NULL,
                                     seed = object$control$seed,
                                     next_covariates = NULL,
                                     max_workers = object$max_workers, next_lag_counts = NULL,
                                     next_history = NULL, ...) {
  if (length(list(...))) stop("Unexpected forecast arguments.", call. = FALSE)
  cfg <- object$control
  first <- max(object$train_rows) + 1L
  last <- nrow(object$Y)
  k <- ncol(object$Y)
  p <- ncol(object$covariates)
  if (is.null(rows)) rows <- seq.int(first, max(first, last))
  rows <- .agls_indices(rows, first, last + 1L, "rows")
  count <- (cfg$n_iter - cfg$burn_mcmc) %/% cfg$thin
  total <- count * length(object$chains)
  if (is.null(draws)) draws <- seq_len(total)
  draws <- .agls_indices(draws, 1L, total, "draws")
  seed <- .agls_integer(seed, "seed")
  Y <- object$Y
  X <- object$lags$X
  Q <- object$covariates
  history <- object$history
  layout <- object$layout
  if (is.null(layout)) layout <- .agls_layout(.agls_dictionary(k, 1L, NULL), k)
  if (!is.null(object$total) && max(rows) > last)
    stop("Split forecasts require rows with supplied total design and lags.")
  if (max(rows) > last) {
    if (p && (!is.numeric(next_covariates) || length(next_covariates) != p ||
              any(!is.finite(next_covariates))))
      stop("Supply next_covariates in training column order for the next time.")
    if (isTRUE(object$lags$aligned)) {
      ids <- as.character(object$lags$lags)
      if (!is.list(next_lag_counts) || anyDuplicated(names(next_lag_counts)) ||
          !setequal(names(next_lag_counts), ids))
        stop("Supply next_lag_counts for each aligned lag.")
      lag_log <- unlist(lapply(next_lag_counts[ids], function(z) {
        if (!is.numeric(z) || length(z) != k || any(!is.finite(z) | z < 0 | z != floor(z)) ||
            (!is.null(names(z)) && !identical(names(z), object$series)))
          stop("Supply next_lag_counts as counts in series order.")
        log1p(z)
      }), use.names = FALSE)
    } else {
      lag_log <- object$lags$next_log
      if (is.null(lag_log)) lag_log <- log1p(Y[last, ])
    }
    if (!is.null(history)) {
      if (!is.numeric(next_history) || length(next_history) != k || any(!is.finite(next_history)) ||
          (!is.null(names(next_history)) && !identical(names(next_history), object$series)))
        stop("Supply next_history in series order.")
      history <- rbind(history, as.numeric(next_history))
    }
    lag <- (lag_log - object$lags$center) / object$lags$scale
    lag[object$constant] <- 0
    X <- rbind(X, lag)
    if (p) Q <- rbind(Q, as.numeric(next_covariates))
    Y <- rbind(Y, numeric(k)) # Unobserved placeholder, never assimilated.
  }
  times <- seq.int(first, max(rows))
  ix <- rows - first + 1L
  X <- X[times, , drop = FALSE]
  if (p) Q <- Q[times, , drop = FALSE]
  if (!is.null(history)) history <- history[times, , drop = FALSE]
  Y <- Y[times, , drop = FALSE]
  fields <- c("pars", if (is.null(cfg$matched)) c("amps", "last"),
              "b", "ell", "beta", if (p) "calendar")
  chain_ids <- (draws - 1L) %/% count + 1L
  selected <- unique(chain_ids)
  workers <- .agls_worker_count(length(selected), max_workers)
  jobs <- lapply(selected, function(id) {
    chain <- object$chains[[id]]
    ids <- draws[chain_ids == id]
    if (is.null(object$draw_store)) chain <- chain[fields]
    list(chain = chain, draws = ids, local = (ids - 1L) %% count + 1L)
  })
  # Socket workers receive just their assigned chains and the common
  # forecast inputs. All chains reuse one Cholesky factor and lag design.
  shared <- list(K = object$graph$K, root = chol(object$graph$K),
                 precision = object$graph$precision, cfg = cfg, fields = fields,
                 path = object$draw_store$path, Y = Y, X = X, layout = layout, history = history,
                 Q = Q, seed = seed, ix = ix, horizon = max(length(times), last - first + 1L),
                 n_draws = length(draws))
  if (!is.null(object$total)) {
    shared$demand <- .agls_predict_total(object$total, object$Y, object$train_rows, times)
    shared$size <- object$total$size
  }
  parts <- .agls_map(jobs, .agls_forecast_job, shared, workers)
  .gls_check_chains(parts, selected)
  # Draw indices increase in chain order. Each chain contributes its
  # sum divided by the overall draw count, including unequal subsets.
  mu <- Reduce(`+`, lapply(parts, "[[", "mean"))
  dimnames(mu) <- list(as.character(rows), object$series)
  combine <- function(field) unlist(lapply(parts, "[[", field), use.names = FALSE)
  shape <- c(length(ix), k, length(draws))
  lambda <- array(combine("lambda"), shape)
  y <- array(combine("y"), shape)
  out <- structure(list(label = "Adaptive GLS", rows = rows, draws = draws, mean = mu,
                 lambda = lambda, y = y, nb_size = combine("nb_size")),
            class = c("gls_adaptive_prediction", "gls_prediction"))
  if (!is.null(cfg$matched)) out$label <- cfg$matched
  if (!is.null(shared$demand)) {
    out$label <- "Adaptive GLS (split)"
    out$total_mean <- shared$demand[ix]
    out$nb_size <- rep(shared$size, length(draws))
  }
  out
}

.agls_forecast_job <- function(job, shared) {
  h <- job$chain
  local <- job$local
  if (!is.null(shared$path)) {
    h <- .gls_read_disk_draws(list(h), shared$path, shared$cfg, local, shared$fields)
    local <- seq_along(local)
  }
  X <- shared$X
  Y <- shared$Y
  Q <- shared$Q
  p <- ncol(Q)
  n <- nrow(Y)
  k <- ncol(Y)
  ix <- shared$ix
  K <- shared$K
  root <- shared$root
  horizon <- shared$horizon
  mu <- matrix(0, length(ix), k)
  lambda <- y <- array(0, c(length(ix), k, length(local)))
  sizes <- if (!is.null(shared$cfg$nb_size_prior)) numeric(length(local))
  for (j in seq_along(local)) {
    r <- local[j]
    par <- h$pars[r, ]
    size <- Inf
    if (!is.null(sizes)) sizes[j] <- size <- par[["nb_size"]]
    if (is.null(shared$cfg$matched)) {
      amp <- h$amps[r, ]
      C <- K * outer(amp, amp)
      variance <- pmax(0, diag(C) - 2 * rowMeans(C) + mean(C))
    }
    layout <- shared$layout
    off <- sweep(.agls_product(X, h$b[r, layout$terms], layout), 2L, h$b[r, layout$intercept], "+")
    if (!is.null(shared$history)) off <- off + shared$history * par[["history_slope"]]
    if (p) off <- off + Q %*% matrix(h$calendar[r, ], p, k)
    H <- .agls_product(X, h$ell[r, ], layout)
    ref <- as.numeric(par[c("ref_m", "ref_C")])
    W <- if (is.null(shared$demand)) {
      .gls_reference(Y, H, off, par[["discount"]], ref, FALSE)$W
    } else .agls_splitReference(Y, H, off, par[["discount"]], ref)$W
    # Reserve the same streams for a prefix and the full held-out panel.
    stream <- (1e6 + shared$seed + job$draws[j]) %% .Machine$integer.max
    set.seed(stream)
    noise <- (matrix(rnorm(horizon * k), horizon, k) %*% root)[seq_len(n), , drop = FALSE]
    level <- rnorm(horizon)[seq_len(n)]
    factor_noise <- rnorm(horizon)[seq_len(n)]
    set.seed((1e6 + stream) %% .Machine$integer.max)
    if (!is.null(shared$cfg$matched)) {
      result <- .agls_rollingMatched(off, Y, shared$precision, noise, level, H,
        h$beta[r, ncol(h$beta)], W, factor_noise, par[["sigma"]], par[["omega"]], size)
    } else if (!is.null(shared$demand)) {
      result <- .agls_rollingSplit(off, Y, shared$precision, noise, h$last[r, ], amp,
        par[["rho"]], H, h$beta[r, ncol(h$beta)], W, factor_noise, shared$demand, shared$size)
    } else result <- .agls_rollingLevel(
      off, Y, seq_len(n) - 1L, shared$precision, noise, h$last[r, ],
      matrix(amp, n, k, byrow = TRUE), par[["rho"]], 7L, 4L,
      par[["h_last"]], rep(par[["q"]], n), level, par[["phi"]],
      matrix(variance, n, k, byrow = TRUE), H, h$beta[r, ncol(h$beta)],
      W, factor_noise, size)
    lambda[, , j] <- result$rate[ix, , drop = FALSE]
    y[, , j] <- result$draw[ix, , drop = FALSE]
    mu <- mu + result$mean[ix, , drop = FALSE] / shared$n_draws
  }
  list(mean = mu, lambda = lambda, y = y, nb_size = sizes)
}

.agls_indices <- function(x, lower, upper, name) {
  if (!is.numeric(x) || !length(x) || any(!is.finite(x) | x != floor(x) |
      x < lower | x > upper) || is.unsorted(x, strictly = TRUE))
    stop(name, " must be increasing integer indices in [", lower, ", ", upper, "].")
  as.integer(x)
}
