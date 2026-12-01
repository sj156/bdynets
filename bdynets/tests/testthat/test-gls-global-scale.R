test_that("global scale slices require representable prior variances and terminate at machine precision", {
  for (s in c(1e-200, 1e-158, 1e200)) {
    expect_error(gls_control(global_scale_interweave = TRUE, discount_tau_scale = s),
                 "finite positive square and reciprocal")
    expect_error(gls_control(global_scale_transport = TRUE, discount_tau_scale = s),
                 "finite positive square and reciprocal")
  }
  slice <- bdynets:::.gls_global_scale_slice
  expect_null(slice(1e100, 1e-100, function(r) 0))
  set.seed(644)
  expect_null(slice(1, 1, function(r) if (r == 1) 0 else NaN))
  expect_error(slice(1, 1, function(r) -Inf), "current global scale")
})

test_that("a noncentered global step preserves the count and reference posterior", {
  set.seed(76103)
  Y <- matrix(c(1, 3, 0, 4, 2, 2, 3, 1), 4L)
  RNB <- matrix(rep(c(9, 12), each = 4L), 4L)
  baseline <- matrix(log(2), 4L, 2L)
  static <- matrix(c(.5, .1, -.8, .2, .1, -.2, .4, -.6), 4L)
  H0 <- array(c(.4, -.5, .3, .9, -.1, .8, .3, -.1), c(4, 2, 1))
  beta <- matrix(c(.1, -.9, .7, .4), ncol = 1)
  attr(beta, "initial") <- .3
  cfg <- gls_control()
  discount <- .8
  prior_scale <- 1.8
  ref_at <- function(tau) bdynets:::reference_path(Y, tau * H0,
    baseline + tau * static, discount, cfg)

  # Independent midpoint quadrature in prior-quantile coordinates.
  n_grid <- 3000L
  angle <- (seq_len(n_grid) - .5) / n_grid * pi / 2
  tau <- prior_scale * tan(angle)
  eta <- static + bdynets:::network_contribution(H0, beta)
  logw <- vapply(tau, function(s) {
    z <- log(RNB) - baseline - s * eta
    ll <- sum(RNB * plogis(z, log.p = TRUE) +
              Y * plogis(z, lower.tail = FALSE, log.p = TRUE))
    if (ll < -100) return(-Inf)
    ll + sum(dnorm(diff(c(attr(beta, "initial"), beta)),
      sd = sqrt(ref_at(s)$W), log = TRUE))
  }, numeric(1L))
  w <- exp(logw - max(logw))
  cdf <- cumsum(w / sum(w))
  cuts <- tau[vapply(c(.25, .50, .75), function(p) which(cdf >= p)[1L], integer(1))]
  initial <- sample(tau, 4500L, prob = w, replace = TRUE)
  updated <- vapply(initial, function(s) {
    state <- bdynets:::.gls_noncentered_global_scale(Y, RNB, log(RNB), baseline,
      baseline + s * static, H0 * s, beta, discount, ref_at(s), s^2, prior_scale, cfg)
    sqrt(state$v)
  }, numeric(1L))
  expect_true(any(initial < cuts[2L] & updated > cuts[2L]))
  expect_true(any(initial > cuts[2L] & updated < cuts[2L]))
  measured <- vapply(cuts, function(cut) mean(updated <= cut), numeric(1L))
  expect_lt(max(abs(measured - c(.25, .50, .75))), .025)
})

test_that("noncentered global scales resume with identical draws and move counters", {
  dir <- tempfile()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  set.seed(76104)
  graph <- gls_grid(2L)
  Y <- matrix(rpois(12L*nrow(graph$edges), 3L), 12L)
  cfg <- gls_control("smoke", discount_update = "collapsed", local_prior_refresh = TRUE,
    global_scale_interweave = TRUE, global_scale_transport = TRUE,
    n_chains = 1L, n_iter = 12L, burn_mcmc = 4L,
    progress_every = 0L, startup_min_static_accepts = 0L, startup_min_static_acceptance = 0)
  fit <- function(path = NULL, resume = FALSE)
    gls_fit_general(Y, graph, matrix(numeric(), 12L, 0L), control = cfg,
      checkpoint_dir = path, checkpoint_every = 3L, chunk_size = 2L, resume = resume)
  full <- fit()$chains[[1]]
  commit <- bdynets:::.gls_commit_chain
  expect_error(with_mocked_bindings(fit(dir), .gls_commit_chain = function(record, dir) {
    commit(record, dir)
    if (record$iteration == 6L) stop("simulated interruption")
  }, .package = "bdynets"), "simulated interruption")
  resumed <- gls_load_draws(fit(dir, TRUE))$chains[[1]]
  for (nm in setdiff(names(full), c("elapsed", "worker_pid")))
    expect_identical(full[[nm]], resumed[[nm]], info = nm)
  expect_gt(full$global_scale_acceptance, 0)
  expect_gt(full$global_scale_mean_abs_log_jump, 0)
  expect_gt(full$global_transport_acceptance, 0)
  expect_equal(full$global_transport_steps, ceiling(cfg$n_iter / ceiling(2*nrow(graph$edges)/nrow(Y))))
})
