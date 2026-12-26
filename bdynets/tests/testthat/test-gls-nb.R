test_that("general GLS stores matched NB size draws in memory and on disk", {
  expect_null(gls_control("smoke")$nb_size_prior)
  for (p in list(c(200, 1.5), c(median = 200, log_sd = 0), c(median = NA, log_sd = 1)))
    expect_error(gls_control("smoke", nb_size_prior = p), "nb_size_prior")
  cfg <- gls_control("smoke", n_iter = 22L, burn_mcmc = 6L, thin = 2L,
    nb_size_prior = c(median = 200, log_sd = 1.5), n_chains = 2L,
    parallel_chains = FALSE, predictive_draws = 6L, progress_every = 0L,
    startup_min_static_acceptance = 0, startup_min_static_accepts = 0L)
  set.seed(418)
  graph <- gls_grid(2L)
  Y <- matrix(1L + rpois(20 * nrow(graph$edges), 30), 20L)
  Q <- cbind(sin(1:20), cos(1:20))
  fit <- function(...) gls_fit_general(Y, graph, Q, 1:14, control = cfg, ...)
  path <- tempfile("nb-draws-")
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  memory <- fit()
  disk <- fit(draw_dir = path, chunk_size = 3L)
  sizes <- gls_read_general_draws(disk, "nb_size")$nb_size
  expect_length(sizes, 16L)
  expect_true(all(is.finite(sizes) & sizes > 0) && sd(sizes) > 0)
  expect_identical(sizes, memory$nb_size)
  expect_identical(sizes, gls_load_draws(disk)$nb_size)
  expect_true("nb_size" %in% summary(disk)$diagnostics$Parameter)
  fc <- predict(disk, rows = 17:20, conditioning_rows = 15:16)
  expect_identical(fc, predict(memory, rows = 17:20, conditioning_rows = 15:16))
  expect_length(fc$nb_size, 6L)
  expect_true(all(fc$nb_size %in% sizes))
  scores <- gls_score(fc, Y)
  cells <- gls_forecast_summary(fc, Y)
  expect_equal(scores$LogScore, mean(cells$log_score))
  expect_equal(scores$Width95, mean(cells$count_upper - cells$count_lower))
})

test_that("NB forecasts integrate the paired size and intensity in the PMF and CDF", {
  mu <- array(c(1, 4, 10, 6, 3, 5, 50, 1, 4, 3, 11, 9), c(2, 2, 3))
  size <- c(2, 30, 200)
  y <- matrix(c(0, 2, 10, 4), 2)
  pred <- list(lambda = mu, nb_size = size, y = array(0, dim(mu)), rows = 1:2, label = "NB")
  z <- gls_forecast_summary(pred, y)
  panel <- gls_count_mixture_forecast(mu, y, size)
  expect_equal(as.vector(panel$logprob), z$log_score)
  expect_equal(as.vector(panel$lower), z$count_lower)
  expect_equal(as.vector(panel$upper), z$count_upper)
  expect_equal(gls_dss_validation_loss(y, mu, nb_size = size),
               -rowMeans(matrix(z$log_score, 2)))
  for (i in 1:4) {
    m <- matrix(mu, 4)[i, ]
    cdf <- function(k) mean(pnbinom(k, size = size, mu = m))
    expect_equal(z$log_score[i], log(mean(dnbinom(y[i], size = size, mu = m))))
    expect_lt(cdf(z$count_lower[i] - 1), .025)
    expect_gte(cdf(z$count_lower[i]), .025)
    expect_lt(cdf(z$count_upper[i] - 1), .975)
    expect_gte(cdf(z$count_upper[i]), .975)
  }
  pred$nb_size <- 30
  expect_error(gls_forecast_summary(pred, y), "size")
  expect_error(gls_dss_validation_loss(y, mu, nb_size = 30), "size")
  pred$nb_size <- NULL
  pois <- gls_forecast_summary(pred, y)
  expect_true(all(pois$count_upper == 0))
  expect_equal(pois$log_score[1], log(mean(dpois(y[1], mu[1, 1, ]))))
})

test_that("study profiles sample size by default with explicit Poisson opt-out", {
  for (profile in c("smoke", "quick", "full"))
    expect_equal(gls_study_control(profile)$nb_size_prior, c(median = 200, log_sd = 1.5))
  expect_null(gls_study_control("smoke", nb_size_prior = NULL)$nb_size_prior)
  expect_error(gls_study_control("smoke", nb_size_prior = c(20, 1)), "nb_size_prior")
})
