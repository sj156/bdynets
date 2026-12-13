test_that("factor translation preserves the predictor and corrects the path density", {
  cfg <- gls_control("smoke", factor_shift = TRUE)
  Y <- matrix(c(2, 4, 3, 1, 3, 2), 3, 2)
  X <- matrix(c(1, 2, -1, 2, -1, 1), 3, 2)
  B <- c(-0.1, 0.25)
  L <- matrix(c(0.15, -0.8), 2, 1)
  H <- array(sweep(X, 2, L[, 1], "*"), c(3, 2, 1))
  baseline <- matrix(log(3), 3, 2)
  offset <- baseline + sweep(X, 2, B, "*")
  beta <- matrix(c(0.8, -0.5, 0.4), 3, 1)
  attr(beta, "initial") <- 1.2
  prior <- c(.5, 1.5)
  ref <- reference_path(Y, H, offset, .8, cfg)
  # Draw the new time-zero value directly conditional on the invariant
  # intercept B + L beta[0], independently of the implementation's delta.
  v <- 1 / (1 + sum(L^2 / prior))
  m <- v * sum(L * (B + L * 1.2) / prior)
  for (seed in 1:12) {
    set.seed(seed)
    b0 <- rnorm(1, m, sqrt(v))
    delta <- b0 - 1.2
    proposed <- reference_path(Y, H, offset - H[,,1] * delta, .8, cfg)
    accept <- log(runif(1)) < factor_log_density(beta, proposed) - factor_log_density(beta, ref)
    set.seed(seed)
    ans <- .gls_shift_factor(Y, H, offset, B, L, beta, prior, .8, ref, cfg)
    expect_identical(!is.null(ans), accept)
    if (!accept) next
    expect_equal(attr(ans$beta, "initial"), b0)
    expect_equal(ans$B, B - L[,1] * delta)
    expect_equal(ans$offset, baseline + sweep(X, 2, ans$B, "*"))
    expect_equal(ans$offset + H[,,1] * c(ans$beta), offset + H[,,1] * c(beta))
    expect_equal(ans$ref, proposed)
  }
})

test_that("factor shifts are opt-in and participate in checkpoint identity", {
  expect_false(gls_control()$factor_shift)
  expect_error(gls_control(factor_shift = NA), "factor_shift")
  expect_error(gls_control(factor_shift = TRUE, static_network = FALSE), "static network")
  graph <- gls_grid(2L)
  set.seed(804)
  Y <- matrix(rpois(25L * nrow(graph$edges), 6), 25)
  cfg <- gls_control("smoke", n_iter = 14L, burn_mcmc = 5L, n_chains = 1L,
    factor_shift = TRUE, interweave_steps = 1L, parallel_chains = FALSE,
    discount_update = "collapsed", progress_every = 0L)
  root <- tempfile("shift-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  run <- function(control, resume = FALSE) gls_fit_general(Y, graph,
    matrix(1:25 / 25, ncol = 1), control = control, checkpoint_dir = root,
    checkpoint_every = 4L, resume = resume)
  commit <- .gls_commit_chain
  expect_error(with_mocked_bindings(run(cfg), .gls_commit_chain = function(record, dir) {
    commit(record, dir)
    if (record$iteration == 8L) stop("interrupted")
  }), "interrupted")
  other <- cfg
  other$factor_shift <- FALSE
  expect_error(run(other, TRUE), "differ from the checkpoint")
  resumed <- run(cfg, TRUE)
  direct <- gls_fit_general(Y, graph, matrix(1:25 / 25, ncol = 1), control = cfg)
  fields <- c("B", "beta_path", "initial_beta", "L", "discount", "tau")
  expect_equal(gls_read_general_draws(resumed, fields), gls_read_general_draws(direct, fields))
  expect_identical(resumed$chains[[1]]$factor_shift_acceptance,
                   direct$chains[[1]]$factor_shift_acceptance)
  expect_gt(resumed$chains[[1]]$factor_shift_acceptance, 0)
})
