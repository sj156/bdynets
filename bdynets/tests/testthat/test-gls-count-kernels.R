test_that("NB grouped likelihood preserves log ratios and seeded slice moves", {
  set.seed(813)
  expect_identical(.gls_nb_tail(c(0, 1, 2, 2, 4)), c(3, 1, 1))
  expect_null(.gls_nb_tail(c(1, 1e9)))
  expect_null(.gls_nb_tail(1.2))
  expect_null(.gls_nb_tail(2, "R"))
  for (y in list(rep(0, 16), 0:1, rpois(130, 9), c(1, 50, 100, 700))) {
    mu <- exp(runif(length(y), -3, 4))
    tail_counts <- .gls_nb_tail(y)
    direct <- function(r) sum(dnbinom(y, size = r, mu = mu, log = TRUE))
    grouped <- function(r) .count_nb_kernel(y, mu, tail_counts, r)
    for (r in c(.001, .5, 4, 30, 1000, 1e6))
      expect_lt(abs((direct(r) - direct(10)) - (grouped(r) - grouped(10))), 1e-7)
    for (prior in list("kowal", "epinow2", c(median = 200, log_sd = 1.5))) {
      move <- function(counts) {
        set.seed(333)
        z <- log(10)
        for (i in 1:8) z <- .gls_log_size_step(z, y, mu, prior, tail_counts = counts)
        list(z, .Random.seed)
      }
      expect_identical(move(tail_counts), move(NULL))
    }
  }
  # A zero mean uses the full density throughout the slice.
  set.seed(105)
  x <- .gls_log_size_step(2, c(0, 2), c(0, 4), "kowal", tail_counts = 1)
  set.seed(105)
  expect_identical(x, .gls_log_size_step(2, c(0, 2), c(0, 4), "kowal"))
  expect_error(.count_nb_kernel(0:2, 1, numeric(), 3), "lengths")
})

test_that("scalar study filtering and FFBS match the R recursions including time zero", {
  expect_error(gls_study_control("smoke", backend = "bad"), "backend")
  cfg <- gls_study_control("smoke")
  old <- cfg
  old$backend <- NULL
  expect_identical(.gls_study_validate_control(old)$backend, "R")
  set.seed(166)
  for (n in c(1L, 23L)) for (k in c(1L, 5L)) {
    Y <- matrix(rpois(n*k, 5), n)
    H <- array(rnorm(n*k, sd = .3), c(n, k, 1L))
    offset <- matrix(rnorm(n*k), n)
    omega <- matrix(rexp(n*k) + .1, n)
    ref <- function(control) .gls_study_reference_filter(Y, NULL, NULL, NULL,
      NULL, NULL, NULL, matrix(1), .95, control, H = H, offset = offset)
    a <- ref(cfg)
    expect_equal(a, ref(old), tolerance = 1e-10)
    set.seed(102)
    r <- .gls_study_ffbs_factor_discount(Y, omega, offset, H, a$W)
    seed <- .Random.seed
    set.seed(102)
    cpp <- .gls_study_ffbs_cpp(Y, omega, offset, H, a$W)
    expect_identical(.Random.seed, seed)
    expect_equal(cpp, r, tolerance = 1e-9)
    expect_equal(nrow(cpp), n + 1L)
  }
  expect_error(.gls_study_newton(Y, H, offset + 100, .95, cfg), "numerical limit")
  expect_error(.gls_study_newton(Y, H, offset, 0, cfg), "Invalid")
  expect_error(.gls_study_newton(Y, H, offset[, -1], .95, cfg), "dimensions")
})

test_that("batched rolling preserves RNG order and issues rates before assimilation", {
  set.seed(159)
  n <- 12L
  k <- 4L
  y <- matrix(rpois(n*k, 7), n)
  h <- array(rnorm(n*k, sd = .3), c(n,k,1L))
  base <- matrix(rnorm(n*k), n)
  initial <- list(m = .3, C = .6)
  for (evolution in c("unit", "discount")) for (rn in list(5, seq(80, 190, 10))) {
    run <- function(Y) {
      set.seed(315)
      .gls_general_roll(Y, list(H = h, base = base), rn, -.3, initial, .95, evolution)
    }
    actual <- run(y)
    seed <- .Random.seed
    set.seed(315)
    beta <- -.3
    ref <- initial
    rates <- matrix(0, n, k)
    for (i in seq_len(n)) {
      z <- forecast_factor_step(beta, ref, .95, evolution, matrix(h[i,,], k),
        base[i,], y[i,], rep_len(rn, n)[i])
      beta <- z$beta
      ref <- z$ref
      rates[i,] <- exp(clamp(z$eta, -15, 12))
    }
    expect_identical(.Random.seed, seed)
    expect_equal(actual, rates, tolerance = 1e-10)
    changed <- y
    changed[5,] <- changed[5,] + 5
    alt <- run(changed)
    expect_identical(actual[1:5,], alt[1:5,])
    expect_false(isTRUE(all.equal(actual[6,], alt[6,])))
  }
  expect_error(.count_roll(y, h, base, 0, rep(1, n), 0, -15, 12, 0, BayesLogit::rpg),
               "positive")
})

test_that("weighted Gram matrices preserve draw pairing, scaling and own lags", {
  set.seed(462)
  n <- 11L
  S <- 6L
  X <- matrix(rnorm(n*3), n)
  for (q in c(0L, 1L, 3L)) {
    Q <- matrix(rnorm(n*q), n, q)
    B <- matrix(rnorm(S*3), S)
    beta <- matrix(rnorm(S*n), S)
    L <- matrix(rnorm(S*3), S)
    gamma <- matrix(rnorm(S*q), S)
    alpha <- rnorm(S)
    for (mode in c("intensity", "fisher", "uniform")) for (sizes in list(NULL, 1:S)) {
      G <- .count_projection_gram(X, B, L, beta, Q, gamma, alpha, as.numeric(sizes),
                                  mode, -2, 1, 7)
      expected <- matrix(0, 3, 3)
      for (s in 1:S) {
        U <- X * sweep(outer(beta[s,], L[s,]), 2, B[s,], "+")
        eta <- alpha[s] + drop(Q %*% gamma[s,]) + rowSums(U)
        w <- .gls_dss_weights(eta, mode, sizes[s], -2, 1, 7)
        expected <- expected + crossprod(U * sqrt(w))
      }
      expect_equal(G, expected, tolerance = 1e-11)
    }
  }
  expect_error(.count_projection_gram(X, B, L, beta, Q, gamma, alpha, 1,
                                       "fisher", -2, 1, 7), "Invalid")
  fit <- list(pairs = data.frame(target = rep(1,3)), alpha = matrix(alpha),
    L = array(L, c(S,3,1)), gamma = array(gamma, c(S,1,3)), final_beta = matrix(0,S),
    beta_path = array(beta, c(S,n,1)), nb_size = 1:S)
  cfg <- gls_control("smoke", likelihood = "nb")
  for (fixed in list(c(TRUE, FALSE, FALSE), rep(TRUE, 3))) {
    obj <- .gls_projection_objective(fit, X, Q, 1:S, 1:3, 1, cfg, B, fixed,
                                     lower = -2, upper = 1, scale = 7)[[1]]
    full <- .count_projection_gram(X, B, L, beta, Q, gamma, alpha, 1:S, "fisher", -2, 1, 7)
    expect_equal(obj$G, full[!fixed,!fixed,drop = FALSE] / (S*n))
    expect_equal(obj$cv, rowSums(obj$G))
    expect_equal(obj$yy, sum(obj$G))
  }
})

test_that("study and general fits agree across backends, priors and validation", {
  set.seed(611)
  graph <- gls_grid(2L)
  Y <- matrix(rpois(23*nrow(graph$edges), 5), 23)
  Q <- matrix(cos(1:23))
  for (prior in list(NULL, "kowal", "epinow2")) for (study in c(FALSE, TRUE)) {
    control <- if (study) gls_study_control else gls_control
    cfg <- control("smoke", nb_size_prior = prior, dss_weight = "fisher",
      n_iter = 10L, burn_mcmc = 4L, thin = 1L, n_chains = 1L,
      parallel_chains = FALSE, progress_every = 100L, predictive_draws = 4L,
      dss_max_draws = 5L, dss_validation_draws = 4L, dss_n_lambda = 5L,
      startup_min_static_acceptance = 0, startup_min_static_accepts = 0L)
    if (study) {
      design <- gls_study_design(cfg)
      panel <- gls_simulate_grid(.1, design)
      train <- function(c) gls_fit_study(panel, design, c)
    } else train <- function(c) gls_fit_general(Y, graph, Q, 1:15, control = c)
    ref <- cfg
    ref$backend <- "R"
    a <- train(cfg)
    b <- train(ref)
    for (key in c("alpha", "gamma", "L", "beta_path", "nb_size", "discount"))
      expect_equal(a[[key]], b[[key]], tolerance = 1e-7, info = key)
    rows <- max(a$train_rows) + 1:3
    p <- gls_dss(a, rows, control = cfg)
    z <- gls_dss(a, rows, control = ref)
    expect_identical(p$selected, z$selected)
    expect_equal(p$d, z$d, tolerance = 1e-8)
    expect_equal(p$validation_loss, z$validation_loss, tolerance = 1e-8)
    fc <- function(c) predict(a, rows = max(rows)+1:3, conditioning_rows = rows,
                              d = p$d, control = c)
    expect_equal(fc(cfg), fc(ref), tolerance = 1e-8)
  }
})

test_that("NB checkpoints restore the grouped kernel and reject changed controls", {
  root <- tempfile("nb-resume-")
  on.exit(unlink(root, recursive = TRUE))
  set.seed(192)
  graph <- gls_grid(2L)
  Y <- matrix(rpois(15L*nrow(graph$edges), 6), 15L)
  Q <- matrix(sin(1:15))
  ctrl <- gls_control("smoke", nb_size_prior = "epinow2", n_chains = 1L,
    n_iter = 10L, burn_mcmc = 4L, parallel_chains = FALSE,
    startup_min_static_acceptance = 0, startup_min_static_accepts = 0L)
  run <- function(folder = NULL, resume = FALSE, cfg = ctrl) {
    gls_fit_general(Y, graph, Q, control = cfg, checkpoint_dir = folder,
                    chunk_size = 2L, checkpoint_every = 3L, resume = resume)
  }
  expected <- run()
  commit <- .gls_commit_chain
  expect_error(with_mocked_bindings(run(root), .gls_commit_chain = function(record, dir) {
    commit(record, dir)
    if (record$iteration == 6L) stop("test interruption")
  }), "test interruption")
  other <- ctrl
  other$backend <- "R"
  expect_error(run(root, TRUE, other), "differ from the checkpoint")
  restored <- gls_load_draws(run(root, TRUE))
  for (field in c("nb_size", "B", "L", "beta_path", "discount"))
    expect_identical(restored[[field]], expected[[field]])
})
