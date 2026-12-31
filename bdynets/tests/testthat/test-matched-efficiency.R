test_that("sparse precision multiplication preserves orientation and the dense fallback", {
  # An asymmetric matrix also detects accidental reversal of edge indices.
  P <- diag(6)
  P[1, 3] <- -.35
  P[4, 1] <- -.2
  X <- matrix(sin(seq_len(54)), 9L)
  mul <- .agls_precision_product(P)
  expect_equal(mul(X), X %*% P, tolerance = 1e-14)
  expect_null(.agls_precision_product(P + .1))
  expect_identical(.agls_transpose_gram() && !identical(getOption("matprod"), "default"), FALSE)
})

test_that("matched resumes skip training and legacy records replay the start exactly", {
  set.seed(731)
  n <- 32L
  x <- sample(12:70, n, replace = TRUE)
  Y <- cbind(a = x, b = x + 1, c = x + sample(1:4, n, replace = TRUE))
  graph <- gls_graph(data.frame(name = letters[1:3]), diag(3)[, c(2, 3, 1)])
  Q <- matrix(cos(seq_len(n)), n)
  history <- matrix(rnorm(3 * n), n)
  cfg <- gls_adaptive_control(n_iter = 18L, burn_mcmc = 6L, n_chains = 1L,
    seed = 191L, matched = "RE-GLS", expanded = TRUE, work_prior = "adaptive",
    projected_scale = .3, innovation_reference = .95, dynamic_shrinkage = TRUE)
  run <- function(path = NULL, resume = FALSE)
    gls_fit_adaptive(Y, graph, Q, 2:26, history = history, control = cfg,
      checkpoint_dir = path, checkpoint_every = 4L, max_workers = 1L, resume = resume)
  expected <- run()$chains[[1L]]
  rng <- .Random.seed
  expect_true(any(expected$pars[, "regression_sweep"] == 0))
  root <- tempfile("matched-resume-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  commit <- .gls_commit_chain
  training <- .agls_training_start
  for (legacy in c(FALSE, TRUE)) {
    path <- file.path(root, as.character(legacy))
    interrupt <- function(record, dir) {
      if (legacy) record$initial <- record$timing <- NULL
      commit(record, dir)
      if (record$iteration == 12L) stop("interrupted before HMC-only sweep")
    }
    expect_error(with_mocked_bindings(run(path), .gls_commit_chain = interrupt,
      .package = "bdynets"), "interrupted before HMC-only sweep")
    searches <- 0L
    count_search <- function(...) {
      searches <<- searches + 1L
      training(...)
    }
    resumed <- with_mocked_bindings(run(path, TRUE), .agls_training_start = count_search,
      .package = "bdynets")
    expect_identical(searches, as.integer(legacy))
    expect_identical(.Random.seed, rng)
    actual <- gls_load_draws(resumed)$chains[[1L]]
    for (key in c("initial_summary", "initial_scores", "pars", "b", "ell", "beta", "calendar"))
      expect_identical(actual[[key]], expected[[key]], info = key)
    expect_identical(names(actual$timing), c("initialization", "sampling"))
    expect_true(all(is.finite(actual$timing) & actual$timing >= 0))
    completed <- with_mocked_bindings(run(path, TRUE),
      .agls_training_start = function(...) stop("repeated training"), .package = "bdynets")
    expect_identical(completed$chains[[1L]]$initial_scores, expected$initial_scores)
    expect_identical(completed$chains[[1L]]$timing, actual$timing)
    expect_identical(.Random.seed, rng)
  }
})
