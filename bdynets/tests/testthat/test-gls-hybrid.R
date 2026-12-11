test_that("partial transport preserves the invariant and has the log-scale Jacobian", {
  set.seed(144)
  g <- exp(rnorm(80, -3))
  g2 <- g * exp(rnorm(80))
  u <- exp(rnorm(80, 0, 4))
  map <- bdynets:::.gls_hybrid_map
  a <- map(g, u, g2)
  b <- map(g2, a$u, g)
  expect_equal(log(b$u / u), rep(0, 80), tolerance = 1e-10)
  expect_equal(a$ratio * b$ratio, rep(1, 80))
  expect_equal(a$log_jac, -b$log_jac)
  expect_equal(g * sqrt(u) - .08 / sqrt(u), g2 * sqrt(a$u) - .08 / sqrt(a$u))
  fn <- function(step) log(map(g, u * exp(2 * step), g2)$u) / 2
  expect_equal(sum(log((fn(1e-5) - fn(-1e-5)) / 2e-5)), a$log_jac, tolerance = 1e-6)
})

test_that("hybrid is the dynamic default and only proposes free scales", {
  expect_true(gls_control()$hybrid_sampler)
  expect_error(gls_control(hybrid_sampler = NA), "TRUE or FALSE")
  set.seed(91)
  graph <- gls_grid(2)
  Y <- matrix(rpois(12 * nrow(graph$edges), 3), 12)
  Q <- matrix(numeric(), 12, 0)
  cfg <- gls_control("smoke", n_total=12L, n_chains=1L, n_iter=18L,
    burn_mcmc=4L, thin=1L, parallel_chains=FALSE, progress_every=0L,
    startup_min_static_accepts=0L, startup_min_static_acceptance=0)
  legacy <- gls_fit(Y, graph, train_rows=1:8, control=cfg)
  expect_true(is.finite(legacy$chains[[1]]$hybrid_tau_acceptance))
  fit <- function(cfg) gls_fit_general(Y, graph, Q, control=cfg)
  a <- fit(cfg)
  expect_null(a$chains[[1]]$hybrid_chi_acceptance)
  expect_gt(a$chains[[1]]$local_refresh_edges, 0)
  cfg$hybrid_sampler <- FALSE
  old <- fit(cfg)
  expect_null(old$chains[[1]]$hybrid_tau_acceptance)
  expect_false(identical(old$tau, a$tau))
  cfg$hybrid_sampler <- TRUE
  cfg$affinity_model <- "graph_laplace"
  cfg$chi_shape <- 2
  cfg$chi_rate <- 3
  cfg$discount_tau_scale <- .2
  learned <- fit(cfg)
  expect_gt(learned$chains[[1]]$hybrid_chi_acceptance, 0)
  expect_gt(learned$chains[[1]]$hybrid_tau_acceptance, 0)
  cfg$fixed_tau <- .05
  cfg$static_network <- FALSE
  fixed <- fit(cfg)
  expect_true(all(fixed$tau == .05))
  expect_true(all(fixed$B == 0))
  expect_null(fixed$chains[[1]]$hybrid_tau_acceptance)
  expect_true(is.finite(fixed$chains[[1]]$hybrid_chi_acceptance))
})
