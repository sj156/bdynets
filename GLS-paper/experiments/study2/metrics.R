s2_primary_metrics <- c("count_MAE", "count_RMSE", "coverage95", "width95", "mean_neg_log_prob")

# Mixtures supply their marginal predictive probabilities and count quantiles.
# For point-only fits the conditional predictive model is Poisson.
s2_forecast_metrics <- function(y, prediction) {
  mu <- prediction$mean
  scores <- if (is.null(prediction$logprob)) {
    bdynets::poisson_forecast_metrics(y, mu)
  } else {
    bdynets::forecast_metrics(y, mu, prediction$lower, prediction$upper, prediction$logprob)
  }
  as.data.frame(as.list(setNames(unname(scores), s2_primary_metrics)))
}
