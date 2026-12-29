test_that("fixed graph and common persistence retain stochastic innovations", {
  set.seed(57)
  y <- matrix(rpois(48, 3), 16L, 3L)
  graph <- gls_graph(data.frame(name = letters[1:3]), matrix(0,3L,3L))
  cfg <- gls_adaptive_control(n_iter = 14, burn_mcmc = 8, n_chains = 2,
    likelihood = "nb", expanded = TRUE, graph_ar = 0, level_ar = .45)
  run <- function(control, ...) gls_fit_adaptive(y, graph, train_rows = 2:13,
    control = control, max_workers = 1L, ...)
  fit <- run(cfg)
  expect_identical(fit$control, cfg)
  for (chain in fit$chains) {
    expect_true(all(chain$pars[, "rho"] == 0))
    expect_true(all(chain$pars[, "phi"] == .45))
    expect_true(all(chain$pars[, c("amp_rms", "common_rms", "q")] > 0))
  }
  expect_false(any(c("rho", "phi") %in% gls_diagnostics(fit)$parameter))
  pr <- predict(fit, rows = 14, draws = 1)
  # With rho = 0 the terminal graph realization cannot affect a forecast.
  mod <- fit
  mod$chains[[1]]$last[1, ] <- c(10, 4, -3)
  expect_identical(predict(mod, rows = 14, draws = 1), pr)
  mod$chains[[1]]$pars[1,"h_last"] <- mod$chains[[1]]$pars[1,"h_last"] + .2
  expect_equal(predict(mod, rows = 14, draws = 1)$mean, exp(.45*.2) * pr$mean)
  path <- tempfile()
  saved <- run(cfg, checkpoint_dir = path, checkpoint_every = 6L)
  expect_identical(predict(saved), predict(fit))
  expect_identical(predict(run(cfg, checkpoint_dir = path, checkpoint_every = 6L, resume = TRUE)),
                   predict(fit))
  cfg$graph_ar <- -.1
  expect_error(run(cfg, checkpoint_dir = path, checkpoint_every = 6L, resume = TRUE), "differ")
  cfg$level_ar <- NULL
  free <- run(cfg)
  expect_true(all(free$chains[[1]]$pars[, "rho"] == -.1))
  expect_gt(sd(free$chains[[1]]$pars[, "phi"]), 0)
  expect_true("phi" %in% gls_diagnostics(free)$parameter)
})

test_that("AR controls reject invalid coefficients and preserve defaults", {
  expect_identical(gls_adaptive_control(), gls_adaptive_control(graph_ar = NULL, level_ar = NULL))
  for (x in list(TRUE, Inf, NaN, c(0, .2), matrix(.1), -.98, .98, 1, "0")) {
    expect_error(gls_adaptive_control(graph_ar = x), "graph_ar")
    expect_error(gls_adaptive_control(level_ar = x), "level_ar")
  }
})
