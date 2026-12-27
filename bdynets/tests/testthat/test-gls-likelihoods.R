test_that("count controls select a single model and preserve legacy fits", {
  for (ctrl in list(gls_control, gls_study_control)) {
    expect_null(ctrl("smoke", likelihood = "poisson")$nb_size_prior)
    expect_identical(ctrl("smoke", likelihood = "nb")$nb_size_prior, "kowal")
    expect_identical(ctrl("smoke", nb_size_prior = "epinow2")$dss_weight, "fisher")
    expect_identical(ctrl("smoke", nb_size_prior = "kowal", dss_weight = "intensity")$dss_weight,
                     "intensity")
    expect_error(ctrl("smoke", likelihood = "nb", nb_size_prior = NULL), "conflicts")
    expect_error(ctrl("smoke", likelihood = "poisson", nb_size_prior = "kowal"), "conflicts")
    expect_error(ctrl("smoke", likelihood = "gamma"), "likelihood")
    expect_error(ctrl("smoke", nb_size_prior = "wrong"), "nb_size_prior")
    p <- c(median = 200, log_sd = 1.5)
    expect_identical(ctrl("smoke", nb_size_prior = p)$dss_weight, "intensity")
  }
  expect_equal(gls_study_control("smoke", "dss_uniform", likelihood = "nb")$dss_weight, "uniform")
})

test_that("log size densities include both Jacobians and start at prior medians", {
  z <- seq(-5, 12, length.out = 101)
  sigma <- exp(-z/2)
  expect_equal(.gls_log_size_prior(z, "kowal"),
               log(2) + dcauchy(exp(z), scale = 10, log = TRUE) + z)
  expect_equal(.gls_log_size_prior(z, "epinow2"),
               log(2) + dnorm(sigma, sd = .25, log = TRUE) + log(sigma/2))
  expect_equal(exp(.gls_initial_log_size("kowal", 2)), 10)
  expect_equal(.gls_initial_log_size("epinow2", 2), -2 * log(qnorm(.75) * .25))
  for (name in c("kowal", "epinow2")) {
    f <- function(x) exp(.gls_log_size_prior(x, name))
    expect_equal(integrate(f, -50, 80, rel.tol = 1e-9)$value, 1, tolerance = 1e-8)
  }
})

test_that("Fisher DSS uses draw-specific conditional information", {
  mu <- c(1, 3, 40, 250)
  expect_equal(.gls_dss_weights(log(mu), "fisher"), mu)
  expect_equal(.gls_dss_weights(log(mu), "intensity", 2), mu)
  expect_equal(.gls_dss_weights(log(mu), "uniform", 2), rep(1, 4))
  expect_error(.gls_dss_weights(log(mu), "fisher", NA_real_), "positive")
  for (r in c(1, 10, 500)) {
    kl <- function(d) (mu + r) * log1p(mu * expm1(d)/(mu + r)) - mu*d
    expect_equal(.gls_dss_weights(log(mu), "fisher", r),
                 (kl(.0001) + kl(-.0001)) / 1e-8, tolerance = 1e-7)
    expect_equal(.gls_dss_weights(log(mu), "fisher", r, scale = 4), mu*r/(mu+r)/4)
  }
})

test_that("general fits, projection and prediction pair stored sizes with rates", {
  graph <- gls_grid(2L)
  set.seed(73)
  Y <- matrix(rpois(21*nrow(graph$edges), 6), 21)
  Q <- cbind(sin(1:21), cos(1:21))
  for (prior in list(NULL, "kowal", "epinow2")) {
    cfg <- gls_control("smoke", nb_size_prior = prior, dss_weight = "fisher",
      n_iter = 20L, burn_mcmc = 8L, thin = 1L, n_chains = 1L,
      parallel_chains = FALSE, progress_every = 0L, predictive_draws = 5L,
      dss_max_draws = 7L, dss_validation_draws = 5L, dss_n_lambda = 5L,
      startup_min_static_acceptance = 0, startup_min_static_accepts = 0L)
    fit <- gls_fit_general(Y, graph, Q, 1:14, control = cfg)
    disk <- gls_fit_general(Y, graph, Q, 1:14, control = cfg,
                            draw_dir = tempfile(), chunk_size = 3L)
    sel <- gls_dss(fit, 15:17)
    expect_equal(sel$path, gls_dss(disk, 15:17)$path)
    fc <- predict(fit, rows = 18:21, conditioning_rows = 15:17, d = sel$d)
    expect_equal(fc, predict(disk, rows = 18:21, conditioning_rows = 15:17, d = sel$d))
    expect_true(all(is.finite(gls_forecast_summary(fc, Y)$log_score)))
    if (is.null(prior)) {
      expect_null(fc$nb_size)
      cfg$dss_weight <- "intensity"
      expect_equal(sel$path, gls_dss(fit, 15:17, cfg)$path)
    } else {
      expect_length(fc$nb_size, 5L)
      expect_true(all(fc$nb_size %in% fit$nb_size) && sd(fc$nb_size) > 0)
      cfg$dss_weight <- "intensity"
      expect_false(isTRUE(all.equal(sel$path, gls_dss(fit, 15:17, cfg)$path)))
    }
  }
})

test_that("study forecasts use the training history and return counts for either family", {
  for (family in c("poisson", "nb")) {
    cfg <- gls_study_control("smoke", likelihood = family, dss_weight = "fisher",
      startup_min_static_acceptance = 0, startup_min_static_accepts = 0L)
    design <- gls_study_design(cfg)
    sim <- gls_simulate_grid(.1, design)
    fit <- gls_fit_study(sim, design, cfg)
    rows <- max(fit$train_rows) + 1:3
    fc <- predict(fit, rows)
    expect_identical(dim(fc$y), dim(fc$lambda))
    expect_true(all(is.finite(gls_forecast_summary(fc, fit$Y)$log_score)))
    expect_identical(is.null(fc$nb_size), family == "poisson")
    future <- fit
    future$Y[(max(rows)+1):nrow(fit$Y), ] <- 1e6
    expect_identical(predict(future, rows), fc)
    if (family == "poisson") {
      sizes <- .gls_study_choose_r_nb_time(future$Y, cfg, fit$train_rows)
      expect_equal(sizes[fit$train_rows],
        .gls_study_choose_r_nb_time(fit$Y[fit$train_rows, ], cfg))
    }
  }
})
