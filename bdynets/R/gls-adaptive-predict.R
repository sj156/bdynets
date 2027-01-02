#' Rolling one-step forecasts for adaptive GLS
#'
#' Each forecast uses observations through the preceding row. For matched
#' Poisson or NB GLS and RE-GLS, a Gaussian approximation carries forward the
#' filtered moments of the dynamic lag factor and any evolving common
#' log level. Each training draw supplies its own terminal state and fixed
#' regression parameters.
#'
#' @details
#' After forecasting a row, GLS uses quadrature with the conditional
#' count likelihood of all receivers. RE-GLS uses expectation propagation
#' with the full covariance of the log rates. A level discount below one
#' enables a separate random walk for the common log level. In this case
#' GLS uses bivariate Gauss-Hermite quadrature and both filters carry
#' forward the joint moments of the level and lag factor. Their covariance
#' enters the integrated means and joint simulations. With discount one,
#' the level stays fixed at its terminal value within each training draw
#' and GLS uses its usual scalar quadrature over the factor.
#' When AR network effects are enabled, the filter carries forward the full
#' joint Gaussian moments of the factor and network effects from the stored
#' terminal state of each draw. The transition uses phi raised to the supplied
#' step count, assuming one step for a new row beyond the supplied panel.
#' Subtracting half the stationary log-effect variance preserves the
#' unconditional multiplier mean. With persistence, its one-step conditional
#' mean depends on previous counts. Zero random-effect variance gives the
#' GLS update. Both filters approximate the state distribution and keep
#' the training draws and their weights fixed.
#'
#' Matched NB fits use the size of each posterior draw in both filter and simulation.
#' The original adaptive and split models retain their own forecast
#' routines. The split model refits the total regression on earlier rows
#' as they arrive and uses the graph and lag factor in the route logits.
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
#' @param rate_moments For matched Poisson or NB fits, also return the marginal
#'   Gaussian log-rate parameters, per-chain mean forecasts and the largest
#'   draw's share of each predictive mean. Requires additional memory for
#'   two arrays the size of `lambda`. The default is `FALSE`.
#' @param ... Reserved for future extensions.
#' @return A gls_prediction. The matrix mean averages the conditional
#'   forecast means, integrating over the next Gaussian innovations.
#'   For matched Poisson or NB fits it also integrates filtered factor
#'   uncertainty. With the same draws, changing the forecast seed affects
#'   the simulations and leaves this mean unchanged.
#'   Split predictions use antithetic innovations for mean allocation,
#'   return total_mean, and simulate a shared gamma demand shock per row.
#'   Forecast rows for this model must already have a supplied total design.
#'   Each receiver has an NB marginal given its probability draw. The joint
#'   counts share a total and are not independent NB draws.
#'   Arrays lambda and y hold simulated rates and counts in time by
#'   receiver by draw order. For NB, nb_size stays paired with each draw.
#'   With `rate_moments = TRUE`, `rate_moments$location` and
#'   `rate_moments$variance` are time by receiver by draw arrays for the
#'   log rate including the network innovation, `chain_mean` is time by
#'   receiver by selected chain, and `max_share` is time by receiver
#'   (undefined if every contribution underflows to zero).
#'   Use [gls_forecast_summary()] to score observed rows.
#' @export
predict.gls_adaptive_fit <- function(object, rows = NULL, draws = NULL,
                                     seed = object$control$seed,
                                     next_covariates = NULL,
                                     max_workers = object$max_workers, next_lag_counts = NULL,
                                     next_history = NULL, rate_moments = FALSE, ...) {
  if (length(list(...))) stop("Unexpected forecast arguments.", call. = FALSE)
  cfg <- object$control
  if (!is.logical(rate_moments) || length(rate_moments)!=1L ||
      !is.null(dim(rate_moments)) || is.na(rate_moments) ||
      (rate_moments && is.null(cfg$matched)))
    stop("rate_moments must be TRUE or FALSE and requires a matched Poisson or NB fit when enabled.")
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
  ar <- !is.null(cfg[["re_ar"]]) && !isTRUE(cfg[["re_ar"]] == 0)
  if (ar) {
    steps <- object[["re_steps"]]
    if (is.null(steps)) steps <- rep.int(1L, last)
    if (length(steps) != last) stop("Invalid number of RE transition gaps.")
    steps <- c(steps, 1L)[times]
  }
  fields <- c("pars", if (is.null(cfg$matched)) c("amps", "last") else if (ar) "last",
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
  # forecast inputs. Matched GLS fixes sigma at zero. Keep the normal draws
  # for stream alignment but omit the unused covariance transform.
  # AR draws use a separate conditional factor in the native filter.
  root <- if (!ar && !identical(cfg$matched, "GLS")) chol(object$graph$K)
  shared <- list(K = object$graph$K, root = root,
                 precision = object$graph$precision, cfg = cfg, fields = fields,
                 path = object$draw_store$path, Y = Y, X = X, layout = layout, history = history,
                 Q = Q, seed = seed, ix = ix, horizon = max(length(times), last - first + 1L),
                 n_draws = length(draws), rate_moments = rate_moments)
  if (ar) shared$re_steps <- steps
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
  if (rate_moments) {
    share <- Reduce(pmax, lapply(parts, "[[", "peak"))/length(draws)/mu
    share[mu==0] <- NA_real_
    dimnames(share) <- dimnames(mu)
    per_chain <- vapply(seq_along(parts), function(i)
      parts[[i]]$mean * (length(draws)/length(jobs[[i]]$draws)), numeric(length(mu)))
    out$rate_moments <- list(location=array(combine("location"),shape),
       variance=array(combine("variance"),shape), max_share=share,
       chain_mean=array(per_chain,c(dim(mu),length(parts)),
         dimnames=c(dimnames(mu),list(as.character(selected)))))
  }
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
  ar <- !is.null(shared$re_steps)
  has_level <- !is.null(shared$cfg[["level_discount"]])
  horizon <- shared$horizon
  mu <- matrix(0, length(ix), k)
  lambda <- y <- array(0, c(length(ix), k, length(local)))
  if (isTRUE(shared$rate_moments)) {
    location <- variance_log <- array(0,dim(y))
    peak <- mu
  }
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
    W <- if (!is.null(shared$cfg$projected_scale)) {
      rep.int(.agls_dynamics(par[["discount"]],shared$cfg$projected_scale)$W,n)
    } else if (is.null(shared$demand)) {
      .gls_reference(Y, H, off, par[["discount"]], ref, FALSE)$W
    } else .agls_splitReference(Y, H, off, par[["discount"]], ref)$W
    # A static common level is a fixed offset conditional on the draw.
    evolve <- FALSE
    if (has_level) {
      delta <- par[["level_discount"]]
      alpha <- par[["level_last"]]
      if (!is.finite(alpha) || !is.finite(delta) || delta <= 0 || delta > 1)
        stop("Invalid stored common level or discount.")
      evolve <- delta < 1
      if (evolve) Wa <- shared$cfg$level_scale^2 * ((1 - delta) / delta)
      else off <- off + alpha
    }
    # Reserve the same streams for a prefix and the full held-out panel.
    stream <- (1e6 + shared$seed + job$draws[j]) %% .Machine$integer.max
    set.seed(stream)
    noise <- matrix(rnorm(horizon * k), horizon, k)
    if (!is.null(root)) noise <- noise %*% root
    noise <- noise[seq_len(n), , drop = FALSE]
    level <- rnorm(horizon)[seq_len(n)]
    factor_noise <- rnorm(horizon)[seq_len(n)]
    # The fresh common RE shock and the persistent level are independent.
    if (evolve) alpha_noise <- rnorm(horizon)[seq_len(n)]
    set.seed((1e6 + stream) %% .Machine$integer.max)
    if (evolve) {
      result <- .agls_filterMatchedLevel(off, Y, K, noise, level, H,
        h$beta[r, ncol(h$beta)], W, factor_noise, par[["sigma"]], par[["omega"]],
        size, alpha, Wa, alpha_noise)
    } else if (ar) {
      result <- .agls_filterMatchedAR(off, Y, K, noise, H, h$beta[r, ncol(h$beta)],
        W, factor_noise, par[["sigma"]], par[["omega"]], size, par[["re_phi"]],
        h$last[r, ], shared$re_steps)
    } else if (!is.null(shared$cfg$matched)) {
      result <- .agls_filterMatched(off, Y, K, noise, level, H,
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
    if (isTRUE(shared$rate_moments)) {
      if (ar || evolve) {
        location[,,j] <- result$location[ix,,drop=FALSE]
        variance_log[,,j] <- result$variance[ix,,drop=FALSE]
      } else {
        s2 <- par[["sigma"]]^2
        location[,,j] <- (off+H*result$prior_m)[ix,,drop=FALSE]-.5*s2
        variance_log[,,j] <- (H^2*result$prior_v)[ix,,drop=FALSE]+s2
      }
      peak <- pmax(peak,result$mean[ix,,drop=FALSE])
    }
    lambda[, , j] <- result$rate[ix, , drop = FALSE]
    y[, , j] <- result$draw[ix, , drop = FALSE]
    mu <- mu + result$mean[ix, , drop = FALSE] / shared$n_draws
  }
  res <- list(mean = mu, lambda = lambda, y = y, nb_size = sizes)
  if (isTRUE(shared$rate_moments))
    res <- c(res,list(location=location,variance=variance_log,peak=peak))
  res
}

.agls_indices <- function(x, lower, upper, name) {
  if (!is.numeric(x) || !length(x) || any(!is.finite(x) | x != floor(x) |
      x < lower | x > upper) || is.unsorted(x, strictly = TRUE))
    stop(name, " must be increasing integer indices in [", lower, ", ", upper, "].")
  as.integer(x)
}
