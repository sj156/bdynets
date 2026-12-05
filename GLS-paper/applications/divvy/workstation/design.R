# Calendar-clock lags of three-hour counts, including intervening weekends.
divvy_lags <- c(1L, 2L, 3L, 4L, 8L, 56L)
divvy_refits <- c("2026-08-03", "2026-08-12", "2026-08-21", "2026-09")
divvy_log_history <- function(counts, train) {
  values <- log1p(counts)
  training <- values[train, , drop = FALSE]
  scale(values, center = colMeans(training),
        scale = pmax(apply(training, 2, sd), 1e-8))
}
