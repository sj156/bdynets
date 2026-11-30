test_that("control profiles are validated", {
  ctrl <- gls_control()
  expect_identical(ctrl$n_iter, 15000L)
  expect_identical(ctrl$burn_mcmc, 2000L)
  expect_identical(ctrl$thin, 1L)
  smoke <- gls_control("smoke")
  expect_s3_class(smoke, "gls_control")
  expect_equal(smoke$n_iter, 80L)
  expect_error(gls_control("smoke", not_a_setting = 1), "Unknown")
  expect_error(gls_control("smoke", 1), "must be named")
  expect_error(gls_control("smoke", factor_dim = 2), "factor_dim = 1")
  expect_error(gls_control("smoke", burn_mcmc = 80), "Require")
  expect_error(gls_control("smoke", progress_every = -1L), "progress_every")
})

test_that("grid and nonlocal pair dictionary are coherent", {
  graph <- gls_grid(3)
  pairs <- gls_pairs(graph, gls_control("smoke"))
  expect_s3_class(graph, "gls_graph")
  expect_equal(dim(graph$A), c(nrow(graph$edges), nrow(graph$edges)))
  expect_true(all(abs(rowSums(graph$W)[rowSums(graph$W) > 0] - 1) < 1e-12))
  expect_true(all(!is.finite(pairs$hop) | pairs$hop >= 2))
  expect_true(all(pairs$affinity > 0))
  expect_equal(sort(unique(pairs$target)), seq_len(nrow(graph$edges)))
})

test_that("multi-hop simulation is reproducible", {
  control <- gls_control(
    "smoke", n_total = 30L, simulation_burn = 20L,
    calibration_length = 30L, calibration_iterations = 1L,
    n_long_pairs = 2L
  )
  first <- gls_simulate_multihop(0.05, 3L, control)
  second <- gls_simulate_multihop(0.05, 3L, control)
  expect_identical(first$simulation$Y, second$simulation$Y)
  expect_equal(nrow(first$simulation$Y), 30L)
  expect_equal(length(first$split$test), 5L)
})

test_that("tiny posterior fit supports diagnostics, DSS, and prediction", {
  skip_on_cran()
  set.seed(42)
  graph <- gls_grid(2)
  Y <- matrix(rpois(12L * nrow(graph$edges), 5), 12L, nrow(graph$edges))
  control <- gls_control(
    "smoke", n_total = 12L, n_iter = 6L, burn_mcmc = 2L,
    n_chains = 1L, thin = 1L, progress_every = 0L,
    shrinkage_substeps = 1L, state_block_substeps = 1L,
    scale_move_steps = 1L, predictive_draws = 2L,
    dss_validation_draws = 2L, dss_max_draws = 2L,
    dss_n_lambda = 3L
  )
  expect_silent(fit <- gls_fit(Y, graph, train_rows = 1:8, control = control))
  expect_s3_class(fit, "gls_fit")
  expect_equal(nrow(fit$alpha), 4L)
  diagnostics <- gls_diagnostics(fit)
  expect_true(all(c("SplitRhat", "ESS", "Converged") %in% names(diagnostics)))
  dss <- gls_dss(fit, 9:10)
  expect_s3_class(dss, "gls_dss")
  pred <- predict(fit, rows = 11:12, conditioning_rows = 9:10,
                  d = dss$d, control = control)
  expect_s3_class(pred, "gls_prediction")
  expect_equal(dim(pred$lambda)[1:2], c(2L, ncol(Y)))
})
