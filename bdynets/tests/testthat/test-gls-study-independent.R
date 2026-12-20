test_that("independent rank-one scales preserve the shared default", {
  base <- gls_study_control("smoke")
  expect_identical(base, gls_study_control("smoke", local_scale_mode = "shared"))
  expect_error(gls_study_control("smoke", local_scale_mode = "typo"), "local_scale_mode")
  expect_error(gls_study_control("smoke", local_scale_mode = "independent", factor_dim = 2L),
               "rank one")
  control <- gls_study_control("smoke", local_scale_mode = "independent", signal_grid = .10,
                               startup_min_static_acceptance = 0, startup_min_static_accepts = 0L)
  design <- gls_study_design(control)
  data <- gls_simulate_grid(.10, design)
  direct <- gls_fit_study(data, design, control)
  disk <- gls_load_draws(gls_fit_study(data, design, control, draw_dir = tempdir(), chunk_size = 3L))
  for (name in c("theta_bar", "L", "tau", "chi", "lambda_pair", "lambda_loading"))
    expect_identical(direct[[name]], disk[[name]])
  expect_equal(dim(direct$lambda_loading), dim(direct$theta_bar))
  expect_true(all(direct$lambda_loading > 0 & direct$lambda_pair > 0))
  expect_true(any(direct$lambda_pair != direct$lambda_loading))
})

test_that("stacked local groups preserve the global shape and graph likelihood", {
  cfg <- gls_study_control("smoke")
  f <- matrix(c(-1, .2, .8), ncol = 1)
  b <- c(.2, .3, -.1)
  l <- c(.1, -.2, .4)
  u <- c(1.4, .5, .8, 2, .9, 3)
  tau2 <- .7
  target <- function(q) bdynets:::.gls_study_log_chi_target_q(q, rbind(f, f),
    c(b^2, (l/cfg$c_ell)^2), u, tau2, cfg, qdim = 1L)
  manual <- function(q) {
    v <- sqrt(tau2 * u) * rep(exp(exp(q) * f[, 1]), 2)
    sum(dnorm(b, sd = v[1:3], log = TRUE)) +
      sum(dnorm(l, sd = cfg$c_ell * v[4:6], log = TRUE)) +
      dgamma(exp(q), cfg$chi_shape, cfg$chi_rate, log = TRUE) + q
  }
  expect_equal(target(.3) - target(-.2), manual(.3) - manual(-.2))
  expect_equal(bdynets:::.gls_study_local_scale_shape(0L), 1)
  expect_equal(bdynets:::.gls_study_global_scale_shape(1L, 3L), 3.5)
})
