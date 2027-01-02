test_that("common shrinkage is optional and restricted to a free RE-GLS share", {
  old <- gls_adaptive_control(matched = "RE-GLS")
  expect_false("common_shrinkage" %in% names(old))
  expect_identical(old, gls_adaptive_control(matched = "RE-GLS", common_shrinkage = FALSE))
  for (bad in list(NA, 1, "yes", c(TRUE, FALSE), logical(0)))
    expect_error(gls_adaptive_control(matched = "RE-GLS", common_shrinkage = bad))
  expect_error(gls_adaptive_control(matched = NULL, common_shrinkage = TRUE))
  expect_error(gls_adaptive_control(matched = "GLS", common_shrinkage = TRUE))
  expect_error(gls_adaptive_control(matched = "RE-GLS", expanded = TRUE,
                                    work_prior = "graph", common_shrinkage = TRUE))
  for (pr in list(NULL, "adaptive", "light")) {
    cfg <- gls_adaptive_control(matched = "RE-GLS", expanded = TRUE,
                                work_prior = pr, common_shrinkage = TRUE)
    expect_true(cfg$common_shrinkage)
    expect_identical(cfg, do.call(gls_adaptive_control, cfg))
  }
})

test_that("the field kernel preserves the aggregate share and independent scale priors", {
  # Start each independent transition at stationarity. The near-zero
  # exposures and zero counts remove the likelihood. The nonidentity K
  # distinguishes a beta prior on the aggregate share from one on omega.
  set.seed(57350)
  B <- 2500L
  K <- .25^abs(outer(1:5, 1:5, "-"))
  root <- chol(K)
  Q <- solve(K)
  s <- sum(Q)
  M <- 13
  Y <- matrix(0, 2L, ncol(K))
  gaps <- c(1L, 3L)
  for (pr in c("default", "adaptive", "light")) {
    phi <- if (pr == "default") 0 else -.6
    L <- t(chol(matrix(c(1, phi^3, phi^3, 1), 2L)))
    q <- rbeta(B, .5, 3)
    omega <- q / (s * (1 - q) + q)
    fraction <- rbeta(B, .5, 3)
    scale <- switch(pr,
      default = abs(rnorm(B)) * log(2) / qnorm(.975),
      adaptive = sqrt(log1p(fraction / ((1 - fraction) * M))),
      light = sqrt(log1p((rnorm(B) / qnorm(.975))^2 / M)))
    out <- vapply(seq_len(B), function(i) {
      h <- drop(L %*% rnorm(2))
      f <- L %*% matrix(rnorm(length(Y)), nrow(Y)) %*% root
      z <- ar_effects(Y, Y - 500, h, f, Q, scale[i], omega[i], M, pr,
                      phi, .3, FALSE, gaps, common_shrinkage = TRUE)
      c(z$omega, z$sigma)
    }, numeric(2L))
    w <- out[1L, ]
    sd <- out[2L, ]
    expect_true(all(is.finite(out)) && all(w > 0 & w < 1 & sd > 0))
    # Both probability integral transforms must be independent uniforms.
    u <- pbeta(w / (w + (1 - w) / s), .5, 3)
    D <- M * expm1(sd^2)
    v <- switch(pr,
      default = 2 * pnorm(sd * qnorm(.975) / log(2)) - 1,
      adaptive = pbeta(D / (1 + D), .5, 3),
      light = 2 * pnorm(sqrt(D) * qnorm(.975)) - 1)
    expect_lt(max(abs(c(mean(u), mean(v)) - .5)), .035)
    expect_lt(max(abs(c(var(u), var(v)) - 1/12)), .012)
    expect_lt(abs(cor(u, v)), .09)
  }
})

test_that("common shrinkage supports iid and learned persistence with checkpointed prediction", {
  set.seed(9142)
  Y <- matrix(rpois(90, 7), 30, 3)
  graph <- gls_graph(data.frame(name = letters[1:3]), matrix(1, 3, 3) - diag(3))
  calendar <- matrix(sin(1:30), 30)
  for (family in c("poisson", "nb")) for (ar in list(0, "learn")) {
    cfg <- gls_adaptive_control(n_iter = 20L, burn_mcmc = 8L, n_chains = 1L,
      seed = 719L, matched = "RE-GLS", likelihood = family, re_ar = ar,
      common_shrinkage = TRUE, expanded = TRUE, work_prior = "adaptive")
    run <- function(path = NULL, resume = FALSE, control = cfg)
      gls_fit_adaptive(Y, graph, calendar, 2:25, control = control,
                       checkpoint_dir = path, checkpoint_every = 4L,
                       resume = resume, max_workers = 1L)
    mem <- run()
    p <- mem$chains[[1L]]$pars
    expect_true(all(p[, "omega"] > 0 & p[, "omega"] < 1))
    expect_identical("re_phi" %in% colnames(p), identical(ar, "learn"))
    ordinary <- cfg
    ordinary$common_shrinkage <- NULL
    expect_false(identical(p[, "omega"], run(control = ordinary)$chains[[1L]]$pars[, "omega"]))
    path <- tempfile()
    run(path)
    restored <- run(path, TRUE)
    expect_identical(gls_load_draws(restored)$chains[[1L]]$pars, p)
    expect_error(run(path, TRUE, ordinary))
    forecast <- function(fit) predict(fit, rows = 26:30, draws = c(1L, 6L, 12L), seed = 28L)
    a <- forecast(mem)
    expect_true(all(is.finite(a$mean)) && all(a$mean > 0))
    expect_identical(forecast(restored), a)
  }
})
