s2_metric_names <- c(count_MAE = "mae", count_RMSE = "rmse", coverage95 = "coverage",
                     width95 = "mean_width", mean_neg_log_prob = "mean_neg_log_prob")
s2_primary_metrics <- names(s2_metric_names)

s2_forecast_metrics <- function(y, prediction) {
  scores <- bdynets::score_count_forecast(y, prediction)
  as.data.frame(as.list(setNames(scores[s2_metric_names], s2_primary_metrics)))
}
