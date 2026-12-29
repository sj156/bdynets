#' Compact summaries of posterior predictive counts
#'
#' Average predictive masses before taking logs. With `nb_size`, the score
#' and equal-tailed intervals use the negative binomial mixture of paired
#' intensity and size draws. Otherwise use a Poisson mixture for the score
#' and empirical quantiles of the predictive counts for the interval.
#' For adaptive GLS the point forecast averages the conditional means
#' integrated over the next innovations.
#' @param prediction A GLS prediction with lambda, y, rows and label.
#' @param Y Full observed time-by-series count matrix.
#' @param level Central predictive interval probability.
#' @param quantile_type R quantile convention for empirical Poisson intervals.
#'   NB intervals use integer quantiles of the mixture CDF.
#' @return A data frame with one row per forecast time and series.
#' @export
gls_forecast_summary <- function(prediction, Y, level = 0.95, quantile_type = 1L) {
  shape <- dim(prediction$lambda)
  rows <- prediction$rows
  if (length(shape) != 3L || any(shape < 1L) ||
      (is.null(prediction$nb_size) && !identical(shape, dim(prediction$y))) || length(rows) != shape[1L] ||
      ncol(Y) != shape[2L] || anyNA(rows) || any(rows < 1 | rows > nrow(Y)) ||
      length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("Incompatible predictive arrays, row indices, or interval level.")
  observed <- as.vector(Y[rows, , drop = FALSE])
  cells <- length(observed)
  intensity <- prediction$lambda
  counts <- prediction$y
  dim(intensity) <- c(cells, shape[3L])
  if (is.null(prediction$nb_size)) dim(counts) <- dim(intensity)
  probs <- (1 + c(-1, 1) * level) / 2
  sizes <- prediction$nb_size
  if (is.null(sizes)) {
    interval <- matrix(0, cells, 2L)
  } else {
    if (!is.numeric(sizes) || length(sizes) != shape[3L] ||
        any(!is.finite(sizes) | sizes <= 0) || any(!is.finite(intensity) | intensity < 0))
      stop("NB forecasts require one positive finite size per draw and nonnegative finite means.")
    interval <- .gls_nb_intervals(intensity, sizes, probs)
  }
  log_score <- numeric(cells)
  for (i in seq_len(cells)) {
    if (is.null(sizes)) {
      interval[i, ] <- stats::quantile(counts[i, ], probs, names = FALSE, type = quantile_type)
      lp <- stats::dpois(observed[i], intensity[i, ], log = TRUE)
    } else {
      lp <- stats::dnbinom(observed[i], size = sizes, mu = intensity[i, ], log = TRUE)
    }
    peak <- max(lp)
    log_score[i] <- if (is.finite(peak)) peak + log(mean(exp(lp - peak))) else peak
  }
  # For adaptive GLS integrate the next latent innovations analytically.
  point <- if (inherits(prediction, "gls_adaptive_prediction"))
    as.vector(prediction$mean) else rowMeans(intensity)
  data.frame(model = prediction$label, row = rep(rows, shape[2L]),
             series = rep(seq_len(shape[2L]), each = shape[1L]), observed = observed,
             mean_intensity = point, count_lower = interval[, 1L],
             count_upper = interval[, 2L], level = level, log_score = log_score)
}

#' Compact matrix forecasts from draws of a Poisson mixture
#' @param lambda Finite nonnegative time-by-series-by-draw intensities.
#' @param observed The observed count matrix for these forecast times.
#' @param draws Optional predictive count draws in the same array layout.
#' @param seed Optional simulation seed when generating predictive counts.
#' @return A list of matrices named mean, lower, upper and logprob.
#' @export
gls_poisson_mixture_forecast <- function(lambda, observed, draws = NULL, seed = NULL) {
  gls_count_mixture_forecast(lambda, observed, draws = draws, seed = seed)
}

#' Matrix forecasts from paired intensity and optional negative binomial size draws
#' @inheritParams gls_poisson_mixture_forecast
#' @param nb_size One size per posterior draw. NULL uses the Poisson mixture.
#' @return A list of matrices named mean, lower, upper and logprob.
#' @export
gls_count_mixture_forecast <- function(lambda, observed, nb_size = NULL, draws = NULL, seed = NULL) {
  shape <- dim(lambda)
  if (!is.numeric(lambda) || length(shape) != 3L || any(shape < 1L) ||
      !identical(dim(observed), shape[1:2]) || any(!is.finite(lambda) | lambda < 0))
    stop("lambda must have finite nonnegative draws for every observed time and series.")
  if (is.null(nb_size) && is.null(draws)) {
    if (!is.null(seed)) set.seed(seed)
    draws <- array(stats::rpois(length(lambda), lambda), shape)
  }
  pred <- list(lambda = lambda, y = draws, nb_size = nb_size, label = "Count mixture", rows = seq_len(shape[1L]))
  summary <- gls_forecast_summary(pred, observed)
  as_panel <- function(values) matrix(values, shape[1L], shape[2L])
  list(mean = as_panel(summary$mean_intensity), logprob = as_panel(summary$log_score),
       lower = as_panel(summary$count_lower), upper = as_panel(summary$count_upper))
}
