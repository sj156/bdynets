test_that("local transport matches the integrated PG likelihood and preserves whitened noise", {
  set.seed(818)
  X <- matrix(rnorm(36), 12, 3)
  X[, 2] <- X[, 1] + 1e-5 * X[, 2]
  D <- cbind(X, X * rnorm(12))
  w <- runif(12, .1, 2)
  y <- rnorm(12)
  u <- c(.1, 1, 10)
  g2 <- c(.8, .7, 1.3)
  system_at <- function(x) .gls_local_system(crossprod(D, D * w), crossprod(D, y * w),
                                            x, .2, g2, .25)
  dense <- function(x) {
    variances <- .2 * g2 * x
    C <- diag(1 / w) + D %*% diag(c(variances, variances * .25^2)) %*% t(D)
    -sum(log(diag(chol(C)))) - .5 * sum(y * solve(C, y)) + sum(.5 * log(x) - log1p(x))
  }
  current <- system_at(u)
  expect_equal(system_at(2 * u)$lp - current$lp, dense(2 * u) - dense(u))
  b <- rnorm(6)
  moved <- FALSE
  for (i in 1:12) {
    fit <- .gls_transport_target(D, w, y, b, u, .2, g2, .25)
    updated <- system_at(fit$u)
    moved <- moved || any(fit$u != u)
    expect_equal(updated$R %*% fit$coef - updated$b, current$R %*% b - current$b)
  }
  expect_true(moved)
})

test_that("variance rebalancing respects fixed scales and preserves edge priors", {
  cfg <- gls_control("smoke", local_scale_transport = TRUE)
  Fg <- matrix(c(-1, .3, .7), ncol = 1L)
  z <- list(v = .01, u = c(1, .3, 2), chi = .8,
            affinity_sq = .gls_study_affinity_from_chi(Fg, .8)^2)
  total <- function(a) a$v * a$affinity_sq * a$u
  set.seed(164)
  for (fixed in c(TRUE, FALSE)) for (learn in c(TRUE, FALSE)) {
    cfg$fixed_tau <- if (fixed) .1 else NULL
    a <- .gls_rebalance_scales(z, .2, cfg, if (learn) Fg else NULL)
    expect_equal(total(a), total(z))
    if (fixed) expect_identical(a$v, z$v)
    if (!learn) expect_identical(a$chi, z$chi)
    expect_equal(.gls_study_affinity_from_chi(Fg, a$chi)^2, a$affinity_sq)
  }
})

test_that("local scale transport is restricted to hybrid general fits with a static term", {
  expect_false(gls_control()$local_scale_transport)
  expect_error(gls_control(local_scale_transport = NA), "local_scale_transport")
  expect_error(gls_control(local_scale_transport = TRUE, hybrid_sampler = FALSE), "hybrid_sampler")
  expect_error(gls_control(local_scale_transport = TRUE, static_network = FALSE), "static network")
  set.seed(294)
  graph <- gls_grid(2L)
  Y <- matrix(rpois(20L * nrow(graph$edges), 5), 20L)
  cfg <- gls_control("smoke", local_scale_transport = TRUE, fixed_tau = .05,
    n_chains = 1L, n_iter = 10L, burn_mcmc = 5L, thin = 1L, progress_every = 0L,
    parallel_chains = FALSE, startup_min_static_accepts = 0L, startup_min_static_acceptance = 0)
  expect_error(gls_fit(Y, graph, train_rows = 1:14, control = cfg), "gls_fit_general")
  fit <- gls_fit_general(Y, graph, matrix(numeric(), 20L, 0L), control = cfg)
  expect_true(all(fit$tau == .05))
  expect_true(all(is.finite(fit$network_rms)))
})

test_that("local transport commits offsets, loadings and prior scales together", {
  set.seed(312)
  cfg <- gls_control("smoke", local_scale_transport = TRUE, fixed_tau = .2)
  # Unordered edges and missing targets exercise the physical target indexing.
  pairs <- data.frame(target = c(3L, 1L, 3L), source = c(4L, 2L, 3L))
  ids <- split(1:3, pairs$target)
  X <- matrix(rnorm(60), 15, 4)
  Y <- matrix(rpois(60, 5), 15, 4)
  beta <- matrix(rnorm(15), 15, 1)
  attr(beta, "initial") <- 0
  z <- list(B = c(.2, .4, .1), L = matrix(c(.1, .05, .07), ncol = 1),
            u = c(.4, 1, 2), v = .04, affinity_sq = rep(1, 3))
  baseline <- matrix(log(5), 15, 4)
  z$offset <- baseline + static_network(X, pairs, z$B)
  z$H <- build_network_array(X, pairs, z$L, 1L, 4L)
  z$ref <- reference_path(Y, z$H, z$offset, .9, cfg)
  run <- function() .gls_local_transport(z, Y, matrix(50, 15, 4), X, pairs, ids, beta,
                                        .9, NA_real_, cfg, NULL)
  rejected <- with_mocked_bindings(run(), accept_reference = function(...) list(accepted = FALSE))
  expect_identical(rejected, z)
  moved <- FALSE
  for (i in 1:12) {
    a <- run()
    moved <- moved || !identical(a$u, z$u)
    expect_equal(a$offset, baseline + static_network(X, pairs, a$B))
    expect_equal(a$H, build_network_array(X, pairs, a$L, 1L, 4L))
    expect_equal(a$ref, reference_path(Y, a$H, a$offset, .9, cfg))
  }
  expect_true(moved)
})
