# Source this file in any base R project. Inputs may be numeric vectors or
# arrays, aligned by position. All cells receive equal weight. Subset all
# inputs to the same evaluation sample before calling (no silent NA removal).
#
# lower and upper are predictive count or response quantiles at the desired
# level (e.g. 0.025 and 0.975). Coverage is a fraction; width is in response
# units. log_prob is the natural log of the predictive mass of each observed
# outcome. Missing optional inputs yield NA for the corresponding metrics.
forecast_metrics <- function(observed, predicted, lower = NULL, upper = NULL,
                             log_prob = NULL) {
  if (!is.numeric(observed) || !length(observed) || any(!is.finite(observed)))
    stop("observed must contain finite numeric observations.")

  check_input <- function(x, label, allow_neg_inf = FALSE) {
    if (!is.numeric(x) || length(x) != length(observed) ||
        !identical(dim(x), dim(observed)))
      stop(label, " must have the same shape as observed.")
    if (anyNA(x) || any(x == Inf) || (!allow_neg_inf && any(x == -Inf)))
      stop(label, " contains invalid values.")
  }

  check_input(predicted, "predicted")
  error <- predicted - observed
  result <- c(mae = mean(abs(error)), rmse = sqrt(mean(error^2)),
              coverage = NA_real_, mean_width = NA_real_,
              mean_neg_log_prob = NA_real_)

  if (xor(is.null(lower), is.null(upper))) stop("Supply both interval bounds.")
  if (!is.null(lower)) {
    check_input(lower, "lower")
    check_input(upper, "upper")
    if (any(lower > upper)) stop("Lower bound exceeds upper bound.")
    result["coverage"] <- mean(lower <= observed & observed <= upper)
    result["mean_width"] <- mean(upper - lower)
  }
  if (!is.null(log_prob)) {
    check_input(log_prob, "log_prob", allow_neg_inf = TRUE)
    if (any(log_prob > 0)) stop("Log probabilities must be nonpositive.")
    result["mean_neg_log_prob"] <- -mean(log_prob)
  }
  result
}

# Poisson plug-in scores for count forecasts. Supply rates on the count
# scale, applying any model-specific clipping before calling this helper.
poisson_count_forecast <- function(observed, rate, level = 0.95) {
  if (!is.numeric(observed) || !length(observed) || any(!is.finite(observed)) ||
      any(observed < 0 | observed != floor(observed)))
    stop("observed must contain nonnegative integer counts.")
  if (!is.numeric(rate) || length(rate) != length(observed) ||
      !identical(dim(rate), dim(observed)) || any(!is.finite(rate) | rate < 0))
    stop("rate must contain finite nonnegative rates matching observed.")
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1) stop("level must lie strictly between 0 and 1.")
  tail_prob <- (1 - level) / 2
  list(mean = rate,
                   lower = stats::qpois(tail_prob, rate),
                   upper = stats::qpois(tail_prob, rate, lower.tail = FALSE),
                   logprob = stats::dpois(observed, rate, log = TRUE))
}

score_count_forecast <- function(observed, forecast) {
  forecast_metrics(observed, forecast$mean, forecast$lower, forecast$upper,
                   forecast$logprob)
}

poisson_forecast_metrics <- function(observed, rate, level = 0.95) {
  score_count_forecast(observed, poisson_count_forecast(observed, rate, level))
}
