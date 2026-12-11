test_that("lag blocks use the observed prehistory and train-only, per-lag scaling", {
  Y <- cbind(a = 1:8, b = 8:1)
  history <- rbind(c(20, 2), c(10, 5))
  train <- 1:5
  predictors <- gls_lag_predictors(Y, train, history, 1:2)
  first <- log1p(rbind(history[2L, ], Y[-8L, ]))
  second <- log1p(rbind(history, Y[1:6, ]))
  raw <- cbind(first, second)
  mu <- colMeans(raw[train, ])
  sd <- apply(raw[train, ], 2L, stats::sd)
  expect_equal(unname(predictors$X), unname(sweep(sweep(raw, 2L, mu), 2L, sd, "/")))
  expect_equal(unname(predictors$center), unname(mu))
  expect_equal(unname(predictors$scale), unname(sd))
  expect_equal(colnames(predictors$X), c("a.lag1", "b.lag1", "a.lag2", "b.lag2"))
  changed <- Y
  changed[7L, ] <- 99
  after <- gls_lag_predictors(changed, train, history, 1:2)
  expect_identical(after$X[1:7, ], predictors$X[1:7, ])
  expect_identical(after$scale, predictors$scale)
  expect_error(gls_lag_predictors(Y, train, history[2L,,drop = FALSE], 1:2), "largest")
  expect_error(gls_lag_predictors(Y, train, lags = 1:2), "pre_history")
  expect_error(gls_lag_predictors(Y, train, history, c(1, 1)), "increasing")
})

test_that("GLS MCMC, rolling forecasts and DSS retain physical sources and lag-specific terms", {
  set.seed(1210)
  edges <- data.frame(name = c("a", "b", "c"))
  A <- matrix(0, 3L, 3L)
  A[cbind(c(1, 3), c(2, 1))] <- 1
  graph <- gls_graph(edges, A)
  pairs <- gls_all_pairs(graph, lags = 1:2)
  expect_equal(as.data.frame(pairs[1:9, c("source", "target", "affinity")]),
               as.data.frame(gls_all_pairs(graph)[, c("source", "target", "affinity")]))
  expect_identical(pairs$lag, rep(1:2, each = 9))
  expect_identical(pairs$affinity[1:9], pairs$affinity[10:18])
  expect_equal(anyDuplicated(pairs$pair), 0)
  # A heterogeneous dictionary retains each site's self lags plus one
  # delayed cross-edge. Reorder terms to rule out positional assumptions.
  pairs <- pairs[rev(which(pairs$source == pairs$target |
                             (pairs$target == 3 & pairs$source == 1 & pairs$lag == 2L))), ]
  Y <- matrix(rpois(90, 4), 30, 3)
  hist <- matrix(1:6, 2, 3)
  Q <- matrix(0, 30, 0)
  ctrl <- gls_control("smoke", n_iter = 16L, burn_mcmc = 8L, thin = 1L,
                      n_chains = 2L, parallel_chains = FALSE, progress_every = 0L,
                      discount_update = "collapsed", discount_grid = (90:99)/100,
                      local_prior_refresh = TRUE, predictive_draws = 4L)
  checkpoint <- tempfile()
  fit <- function(resume = FALSE, dict = pairs) gls_fit_general(Y, graph, Q, 1:18,
    pre_history = hist, pairs = dict, control = ctrl, checkpoint_dir = checkpoint,
    checkpoint_every = 4L, chunk_size = 4L, resume = resume)
  x <- fit()
  expect_identical(x$pairs$source, pairs$source)
  expect_identical(x$pairs$target, pairs$target)
  expect_identical(x$pairs$predictor, as.integer(pairs$source + (pairs$lag - 1L) * ncol(Y)))
  expect_equal(anyDuplicated(x$pairs$pair), 0)
  dss <- gls_experiment_dss(x, 19:24)
  expect_length(dss$d, nrow(pairs))
  expect_true(length(dss$path$validation_loss) > 0L && all(is.finite(dss$path$validation_loss)))
  forecast <- predict(x, 25:30, conditioning_rows = 19:24, d = dss$d)
  expect_identical(dim(forecast$lambda), c(6L, 3L, 4L))
  expect_identical(predict(fit(TRUE), 25:30, conditioning_rows = 19:24,
                           d = dss$d)$lambda, forecast$lambda)
  expect_error(fit(TRUE, pairs[-1L, ]), "differ from the checkpoint")
  expect_error(gls_fit_general(Y, graph, Q, 1:18, pairs = pairs, control = ctrl), "pre_history")

  # A single delayed edge's static effect and loading must multiply precisely
  # the lag-2 source column, with zero contribution to every other target.
  active <- pairs$source == 1 & pairs$target == 3 & pairs$lag == 2
  alpha <- rep(0, 3)
  params <- numeric(nrow(pairs))
  params[active] <- 0.7
  design <- .gls_general_prediction_design(x$X, Q, x$pairs, alpha, matrix(0, 3, 0),
                                           params, matrix(2*params, ncol = 1))
  expected <- matrix(0, nrow(Y), ncol(Y))
  expected[, 3] <- 0.7*x$X[, 4]
  expect_equal(design$base, expected)
  expect_equal(design$H[, , 1], 2*expected)
  # Sparse and dense rectangular products are used by the restricted and full fits.
  expect_equal(.gls_pair_product(x$X, data.frame(source = 4L, target = 3L), .7, 3L), expected)
})

test_that("nonconsecutive lags agree with supplied calendar counts throughout hybrid fitting", {
  set.seed(716)
  Y <- matrix(rpois(30 * 3, 4), 30L, 3L, dimnames = list(NULL, letters[1:3]))
  Q <- matrix(sin(1:30), 30L, 1L)
  hist <- matrix(1:9, 3L, 3L)
  graph <- gls_graph(data.frame(name = colnames(Y)), matrix(c(0,1,0,0,0,1,0,0,0), 3))
  ctrl <- gls_control("smoke", n_iter = 24L, burn_mcmc = 8L, n_chains = 1L,
    progress_every = 0L, parallel_chains = FALSE, thin = 1L, predictive_draws = 8L,
    affinity_model = "graph_laplace", global_scale_transport = TRUE,
    global_scale_interweave = TRUE, discount_update = "collapsed")
  tr <- 1:18
  y0 <- rbind(hist, Y)
  blocks <- list("3" = y0[1:30, ], "1" = y0[3:32, ])
  fit <- function(...) gls_fit_general(Y, graph, Q, tr, control = ctrl, ...)
  a <- fit(pre_history = hist, lags = c(1, 3))
  cp <- tempfile()
  b <- fit(lags = c(1, 3), lag_counts = blocks, checkpoint_dir = cp)
  expect_identical(a$X, b$X)
  expect_identical(a$lags, c(1L, 3L))
  expect_identical(a$pairs$predictor, a$pairs$source + 3L * (a$pairs$lag == 3L))
  expect_identical(a$affinity_features[1:9, 1], a$affinity_features[10:18, 1])
  expect_identical(predict(a, 25:30, 19:24)$lambda, predict(b, 25:30, 19:24)$lambda)
  d <- gls_experiment_dss(a, 19:24, keep_own = TRUE)
  expect_true(all(d$d[a$pairs$target == a$pairs$source] == 1))
  expect_true(all(is.finite(d$path$validation_loss)))
  # Reconstruct directly, independently of the prediction and sampler code.
  for (s in c(1L, nrow(a$B))) {
    Z <- a$X[tr, a$pairs$predictor]
    terms <- Z * (matrix(a$B[s, ], length(tr), ncol(Z), byrow = TRUE) +
                    tcrossprod(a$beta_path[s, , 1], a$L[s, , 1]))
    expect_equal(a$network_rms[s], sqrt(mean(rowsum(t(terms), a$pairs$target)^2)), tolerance = 1e-9)
  }
  changed <- blocks
  changed[["3"]][30, 1] <- 0.123
  expect_error(fit(lags = c(1, 3), lag_counts = changed, checkpoint_dir = cp, resume = TRUE),
               "differ from the checkpoint")
  expect_error(fit(lags = c(1, 3), lag_counts = blocks[1]), "lag_counts")
  expect_error(fit(lags = c(1, 3), lag_counts = unname(blocks)), "lag_counts")
  expect_error(fit(lags = c(1, 3), lag_counts = lapply(blocks, function(z) z[, 3:1])), "series order")
  expect_error(fit(lags = c(1, 3), lag_counts = blocks, pre_history = hist), "only one")
  expect_error(fit(lags = 1:2, pairs = a$pairs), "custom pairs")
  expect_error(fit(pairs = rbind(a$pairs, a$pairs[1, ]), pre_history = hist), "unique")
  expect_error(gls_fit(Y, graph, tr, pairs = a$pairs), "gls_fit_general")
  old <- fit(pre_history = hist)
  one <- fit(pre_history = hist, lags = 1L)
  expect_identical(old$X, one$X)
  expect_identical(old$B, one$B)
  expect_identical(old$L, one$L)
  expect_identical(predict(old, 19:24)$lambda, predict(one, 19:24)$lambda)
})

test_that("rectangular products retain the highest lag in both implementations", {
  x <- matrix(seq_len(60) * 0.2, 5, 12)
  p <- data.frame(source = c(12L, 1L, 12L), target = c(2L, 1L, 2L))
  want <- cbind(2 * x[, 1], 4 * x[, 12], 0)
  expect_equal(.gls_pair_product(x, p, c(1, 2, 3), 3L), want)
  expect_equal(.gls_pair_product(x, rbind(p, p), rep(c(1, 2, 3)/2, 2), 3L), want)
  expect_error(.gls_pair_product_cpp(x, 13L, 1L, 1, 3L), "dimensions")
  expect_error(.gls_pair_product_cpp(x, 12L, 4L, 1, 3L), "dimensions")
})
