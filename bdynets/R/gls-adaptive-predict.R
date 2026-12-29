#' Rolling one-step forecasts for adaptive GLS
#'
#' Forecasts use observed lags through the preceding row. The common level,
#' graph field, and dynamic lag factor are propagated jointly. A rolling
#' approximation refreshes the four most recent latent states using seven
#' sweeps per arrival. Parameters and training transformations stay fixed.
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
#' @param ... Reserved for future extensions.
#' @return A gls_prediction. The matrix mean averages the conditional
#'   forecast means, integrating over the next Gaussian innovations.
#'   Arrays lambda and y hold simulated rates and counts in time by
#'   receiver by draw order. For NB, nb_size stays paired with each draw.
#'   Use [gls_forecast_summary()] to score observed rows.
#' @export
predict.gls_adaptive_fit <- function(object, rows = NULL, draws = NULL,
                                     seed = object$control$seed,
                                     next_covariates = NULL, ...) {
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
  if (max(rows) > last) {
    if (p && (!is.numeric(next_covariates) || length(next_covariates) != p ||
              any(!is.finite(next_covariates))))
      stop("Supply next_covariates in training column order for the next time.")
    lag <- (log1p(Y[last, ]) - object$lags$center) / object$lags$scale
    lag[object$constant] <- 0
    X <- rbind(X, lag)
    if (p) Q <- rbind(Q, as.numeric(next_covariates))
    Y <- rbind(Y, numeric(k)) # Unobserved placeholder, never assimilated.
  }
  times <- seq.int(first, max(rows))
  ix <- rows - first + 1L
  X <- X[times, , drop = FALSE]
  if (p) Q <- Q[times, , drop = FALSE]
  Y <- Y[times, , drop = FALSE]
  n <- length(times)
  K <- object$graph$K
  root <- chol(K)
  mu <- matrix(0, length(ix), k, dimnames = list(as.character(rows), object$series))
  lambda <- y <- array(0, c(length(ix), k, length(draws)))
  sizes <- if (!is.null(cfg$nb_size_prior)) numeric(length(draws))
  fields <- c("pars", "amps", "last", "b", "ell", "beta", if (p) "calendar")
  for (chain in object$chains) {
    ids <- which((draws - 1L) %/% count + 1L == chain$chain_id)
    if (!length(ids)) next
    local <- (draws[ids] - 1L) %% count + 1L
    h <- chain
    if (!is.null(object$draw_store)) {
      h <- .gls_read_disk_draws(list(chain), object$draw_store$path, cfg, local, fields)
      local <- seq_along(ids)
    }
    for (j in seq_along(ids)) {
      r <- local[j]
      index <- ids[j]
      par <- h$pars[r, ]
      size <- Inf
      if (!is.null(sizes)) sizes[index] <- size <- par[["nb_size"]]
      amp <- h$amps[r, ]
      C <- K * outer(amp, amp)
      variance <- pmax(0, diag(C) - 2 * rowMeans(C) + mean(C))
      off <- cbind(1, X) %*% matrix(h$b[r, ], ncol = k)
      if (p) off <- off + Q %*% matrix(h$calendar[r, ], p, k)
      H <- X %*% matrix(h$ell[r, ], k, k)
      ref <- as.numeric(par[c("ref_m", "ref_C")])
      W <- .gls_reference(Y, H, off, par[["discount"]], ref, FALSE)$W
      # Reserve the same streams for a prefix and the full held-out panel.
      stream <- (1e6 + seed + draws[index]) %% .Machine$integer.max
      set.seed(stream)
      horizon <- max(n, last - first + 1L)
      noise <- (matrix(rnorm(horizon * k), horizon, k) %*% root)[seq_len(n), , drop = FALSE]
      level <- rnorm(horizon)[seq_len(n)]
      factor_noise <- rnorm(horizon)[seq_len(n)]
      set.seed((1e6 + stream) %% .Machine$integer.max)
      result <- .agls_rollingLevel(
        off, Y, seq_len(n) - 1L, object$graph$precision, noise, h$last[r, ],
        matrix(amp, n, k, byrow = TRUE), par[["rho"]], 7L, 4L,
        par[["h_last"]], rep(par[["q"]], n), level, par[["phi"]],
        matrix(variance, n, k, byrow = TRUE), H, h$beta[r, ncol(h$beta)],
        W, factor_noise, size)
      lambda[, , index] <- result$rate[ix, , drop = FALSE]
      y[, , index] <- result$draw[ix, , drop = FALSE]
      mu <- mu + result$mean[ix, , drop = FALSE] / length(draws)
    }
  }
  structure(list(label = "Adaptive GLS", rows = rows, draws = draws, mean = mu,
                 lambda = lambda, y = y, nb_size = sizes), class = c("gls_adaptive_prediction", "gls_prediction"))
}

.agls_indices <- function(x, lower, upper, name) {
  if (!is.numeric(x) || !length(x) || any(!is.finite(x) | x != floor(x) |
      x < lower | x > upper) || is.unsorted(x, strictly = TRUE))
    stop(name, " must be increasing integer indices in [", lower, ", ", upper, "].")
  as.integer(x)
}
