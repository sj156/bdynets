test_that("scores include zeros, interval endpoints and impossible counts", {
  score <- forecast_metrics(c(0, 3), c(1, 3), c(0, 2), c(1, 3), log(c(.5, .25)))
  expect_equal(unname(score), c(.5, sqrt(.5), 1, 1, 1.5 * log(2)))
  expect_equal(unname(poisson_forecast_metrics(1, 0)[5]), Inf)
  expect_true(all(is.na(forecast_metrics(0, 1)[3:5])))
  expect_error(forecast_metrics(matrix(1), 1), "shape")
})

test_that("an odd-length panel has aligned forecasts and an untouched last target", {
  set.seed(15)
  graph <- gls_grid(2)
  Y <- matrix(rpois(65 * nrow(graph$edges), 3), 65)
  run <- function(y) gls_rolling_comparison(y, graph, methods = "pooled-pnar")
  first <- run(Y)
  Y[65, ] <- Y[65, ] + 20
  second <- run(Y)
  expect_identical(first$split$test, 33:65)
  expect_equal(first$forecasts[[1]]$mean, second$forecasts[[1]]$mean)
  expect_equal(dim(first$forecasts[[1]]$mean), c(33, ncol(Y)))
  expect_gt(second$metrics$rmse, first$metrics$rmse)
})

test_that("shared split and Poisson forecast agree with the public scorer", {
  split <- rolling_half_split(65)
  expect_identical(split$test, 33:65)
  expect_equal(lengths(rolling_half_split(1800)), c(train = 720, validation = 180, test = 900))
  observed <- matrix(c(1, 0), 2)
  rate <- pmax(matrix(c(-1, 2), 2), 0)
  f <- poisson_count_forecast(observed, rate)
  expect_equal(f$logprob[1], -Inf)
  expect_identical(score_count_forecast(observed, f), poisson_forecast_metrics(observed, rate))
})
