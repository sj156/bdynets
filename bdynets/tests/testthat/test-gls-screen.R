test_that("screening uses strict inequalities and preserves sign reversals", {
  reversal <- c(-0.02, 0.02)
  a <- cbind(c(0, 0.02), c(0.01, 0.01), rep(sqrt(mean(reversal^2)), 2))
  ans <- gls_screen(a)
  expect_equal(ans$exceedance_probability, c(.5, 0, 1))
  expect_identical(ans$selected, c(FALSE, FALSE, TRUE))
  expect_equal(gls_screen(a, c_A = .49)$selected, c(TRUE, FALSE, TRUE))
  expect_false(any(gls_screen(a, delta_A = .02)$selected))
  expect_error(gls_screen(-a), "nonnegative")
  expect_error(gls_screen(a, c_A = NA), "c_A")
  expect_error(gls_control(selection = "other"), "selection")
  expect_error(gls_study_control("smoke", delta_A = 0), "delta_A")
  expect_equal(gls_control(pip_cutoff = .8)$c_A, .8)
  expect_error(gls_control(pip_cutoff = .8, c_A = .7), "disagree")
  expect_equal(gls_control()$selection, "amplitude")
})

test_that("default grid workflow screens links without running DSS", {
  skip_if_not_installed("BayesLogit")
  with_mocked_bindings({
    cfg <- gls_study_control("smoke", signal_grid = 0.1,
      startup_min_static_acceptance = 0, startup_min_static_accepts = 0L)
    scenario <- gls_run_grid_scenario(.1, gls_study_design(cfg), cfg)
    expect_null(scenario$dss)
    expect_null(scenario$predictions$dss)
    expect_false("GLSS" %in% scenario$performance$Model)
    expect_identical(scenario$selection$selected, gls_screen(scenario$fit)$selected)
  }, gls_dss = function(...) stop("unexpected DSS"), .package = "bdynets")
})
