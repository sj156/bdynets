# End-to-end paired scorer on a small dynamic fit. Test outcomes cannot change
# candidate losses or the chosen supports. Two chains exercise stability checks.
library(bdynets)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
scripts <- file.path(dirname(dirname(normalizePath(script))), "directed-grid", "paired-panel", "scripts")
source(file.path(scripts, "score_grid.R"))
cfg <- gls_study_control("smoke", n_total = 80L, train_fraction = .4,
  validation_fraction = .1, n_chains = 2L, parallel_chains = FALSE,
  factor_dim = 1L, dss_predictive_tolerance = .007, dss_validation_draws = 4L, predictive_draws = 4L,
  startup_min_static_acceptance = 0, startup_min_static_accepts = 0L)
design <- gls_study_design(cfg)
sim <- gls_simulate_grid(.1, design, cfg)
fit <- gls_fit_study(sim, design, cfg)
fit$method <- "dynamic_physical"
input <- list(Y = fit$Y, covariates = fit$covariates, case_id = "tiny",
  signal = .1, pairs = fit$pairs, split = fit$split, truth_lambda = sim$lambda,
  truth_theta = sim$theta)
first <- grid_score_fit(input, fit, scripts)
test <- input$split$test
input$Y[test, ] <- input$Y[test, ] + 4
fit$Y <- input$Y
second <- grid_score_fit(input, fit, scripts)
stopifnot(nrow(first$validation_time_deviance) == 8L,
          identical(first$validation_time_deviance, second$validation_time_deviance),
          identical(first$selections, second$selections),
          !"test_deviance" %in% names(first$path),
          !identical(first$scores$count_MAE, second$scores$count_MAE))
