test_that("directed-grid study design and DGP are reproducible", {
  control <- gls_study_control("smoke")
  design <- gls_study_design(control)
  first <- gls_simulate_grid(0.1, design)
  second <- gls_simulate_grid(0.1, design)

  expect_s3_class(control, "gls_study_control")
  expect_s3_class(design, "gls_study_design")
  expect_s3_class(first, "gls_study_simulation")
  expect_equal(nrow(design$pairs), nrow(design$graph$edges)^2)
  expect_identical(first$Y, second$Y)
  expect_identical(first$lambda, second$lambda)
})

test_that("neighbor recovery figure respects source-to-target direction", {
  skip_if_not_installed("ggplot2")
  design <- gls_study_design(gls_study_control("smoke"))
  selection <- design$pairs
  selection$signal <- 0.1
  selection$is_active <- selection$pair_id %in% design$active_pairs$pair_id
  selection$DSS_selected <- selection$is_active
  false_positive <- which(selection$target == 1L & !selection$is_active)[1L]
  selection$DSS_selected[false_positive] <- TRUE

  result <- gls_plot_neighbor_recovery(
    selection, design$graph, target_edge = "e1"
  )

  expect_s3_class(result$plot, "ggplot")
  expect_identical(result$target_edge, 1L)
  expect_true(all(result$pairs$target == 1L))
  expect_identical(result$summary$FP, 1L)
  expect_equal(result$summary$true_neighbors,
               sum(selection$target == 1L & selection$is_active))
})

test_that("Graph-Laplace tau-one option follows Appendix A.2", {
  control <- gls_study_control(
    "smoke", shrinkage_spec = "graph_laplace_tau1",
    graph_laplace_rho0 = 0.8
  )
  design <- gls_study_design(control)
  feature <- design$affinity_features[, 1L]

  expect_identical(colnames(design$affinity_features), "graph_laplace")
  expect_equal(mean(feature), 0, tolerance = 1e-12)
  expect_equal(mean(feature^2), 1, tolerance = 1e-12)
  expect_equal(attr(design$affinity_features, "rho0"), 0.8)
  expect_true(all(attr(design$affinity_features, "raw_score") >= -1e-12))
})

test_that("Graph-Laplace tau-one sampler keeps tau fixed", {
  skip_if_not_installed("BayesLogit")
  control <- gls_study_control(
    "smoke", signal_grid = 0.1,
    shrinkage_spec = "graph_laplace_tau1",
    startup_min_static_acceptance = 0,
    startup_min_static_accepts = 0L
  )
  design <- gls_study_design(control)
  simulation <- gls_simulate_grid(0.1, design)
  fit <- gls_fit_study(simulation, design, control)
  diagnostic <- gls_diagnostics(fit)

  expect_identical(unique(fit$tau), 1)
  expect_true(all(is.na(fit$acceptance$joint_scale)))
  expect_identical(unique(fit$acceptance$joint_scale_method), "fixed_tau_1")
  expect_identical(diagnostic$ParameterType[1L], "tau_fixed")
  expect_true(diagnostic$Converged[1L])
  missing <- diagnostic$ParameterType != "tau_fixed" & is.na(diagnostic$SplitRhat)
  if (control$n_chains == 1L) expect_true(any(missing))
  expect_false(any(diagnostic$PassRhat[missing]))
  expect_false(any(diagnostic$Converged[missing]))
  expect_true(any(diagnostic$ParameterType == "theta_total"))
  expect_false(any(diagnostic$ParameterType %in%
    c("theta_bar", "loading", "beta_terminal")))
})

test_that("Graph-Laplace sampler supports a configured fixed tau", {
  skip_if_not_installed("BayesLogit")
  control <- gls_study_control(
    "smoke", signal_grid = 0.1,
    shrinkage_spec = "graph_laplace_fixed_tau", fixed_tau = 0.025,
    startup_min_static_acceptance = 0,
    startup_min_static_accepts = 0L
  )
  design <- gls_study_design(control)
  simulation <- gls_simulate_grid(0.1, design)
  fit <- gls_fit_study(simulation, design, control)
  diagnostic <- gls_diagnostics(fit)

  expect_equal(unique(fit$tau), 0.025)
  expect_identical(unique(fit$acceptance$joint_scale_method),
                   "fixed_tau_0.025")
  expect_identical(diagnostic$Parameter[1L], "tau=0.025 (fixed)")
})

test_that("tau 0.001 sensitivity preset preserves the full-run schedule", {
  control <- gls_study_control("full", sensitivity = "graph_laplace_tau0001")

  expect_identical(control$shrinkage_spec, "graph_laplace_fixed_tau")
  expect_equal(control$fixed_tau, 0.001)
  full <- gls_study_control("full")
  schedule <- c("n_iter", "burn_mcmc", "n_chains")
  expect_identical(control[schedule], full[schedule])
  expect_equal(control$dss_predictive_tolerance, 0.01)
  expect_identical(control$dss_path_eval_stride, 1L)
})

test_that("smoke study runs GLS, DSS, prediction, and PNAR", {
  skip_if_not_installed("BayesLogit")
  control <- gls_study_control(
    "smoke", signal_grid = 0.1,
    startup_min_static_acceptance = 0,
    startup_min_static_accepts = 0L
  )
  design <- gls_study_design(control)
  scenario <- gls_run_grid_scenario(0.1, design, control)

  expect_s3_class(scenario, "gls_study_scenario")
  expect_s3_class(scenario$fit, "gls_study_fit")
  expect_s3_class(scenario$dss, "gls_dss")
  expect_setequal(
    scenario$performance$Model,
    c("GLS", "GLSS",
      "PNAR(1), physical W", "PNAR(2), physical W")
  )
  expect_equal(length(scenario$dss$d), nrow(design$pairs))
})

test_that("adaptive grid fits retain and diagnose the fitted pooling prior", {
  skip_if_not_installed("BayesLogit")
  control <- gls_study_control("smoke", baseline_pooling = "adaptive")
  design <- gls_study_design(control)
  panel <- gls_simulate_grid(0.1, design)
  memory <- gls_fit_study(panel, design, control)
  held_out <- c(memory$split$validation, memory$split$test)
  panel$Y[held_out, ] <- panel$Y[held_out, ] + 1
  disk <- gls_load_draws(gls_fit_study(panel, design, control,
    draw_dir = tempdir(), chunk_size = 3L))
  for (field in c("baseline_center", "baseline_global_scale", "alpha", "gamma", "theta_bar"))
    expect_identical(memory[[field]], disk[[field]])
  expect_equal(ncol(disk$baseline_center), 1L + ncol(disk$covariates))
  expect_true(all(is.finite(disk$baseline_center)))
  expect_equal(ncol(disk$baseline_global_scale), 1L)
  for (j in seq_len(dim(disk$gamma)[3L])) {
    for (i in seq_len(dim(disk$gamma)[2L])) {
      expect_equal(disk$gamma[, i, j], unname(disk$baseline_center[, j + 1L]))
    }
  }
  expect_true(all(is.finite(disk$baseline_global_scale) & disk$baseline_global_scale > 0))
  types <- gls_diagnostics(disk)$ParameterType
  expect_true(all(c("baseline_center", "baseline_global_scale") %in% types))
})
