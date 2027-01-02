test_that("matched controls preserve the shared priors and exclude AR effects", {
  expect_null(gls_adaptive_control(matched = NULL)$matched)
  a <- gls_adaptive_control(matched = "GLS", likelihood = "nb")
  b <- gls_adaptive_control(matched = "RE-GLS", likelihood = "nb")
  expect_identical(a[names(a) != "matched"], b[names(b) != "matched"])
  expect_equal(c(a$graph_ar, a$level_ar, a$center_sweeps), c(0, 0, 0))
  expect_false(a$interweave)
  expect_error(gls_adaptive_control(matched = "RE"), "Matched")
  expect_error(gls_adaptive_control(matched = "GLS", graph_ar = .5), "Matched")
  expect_error(gls_adaptive_control(matched = "RE-GLS", level_ar = .2), "Matched")
  expect_error(gls_adaptive_control(matched = "GLS", likelihood = "split"), "Matched")
})

test_that("packed regressions and path densities agree with R calculations", {
  set.seed(29)
  X <- matrix(rnorm(60), 10)
  cols <- list(c(6L, 3L), integer(), 1L)
  Q <- matrix(rnorm(20), 10)
  beta <- rnorm(11)
  W <- exp(rnorm(10))
  expect_equal(.agls_log_W(beta, W), -.5 * sum(log(W) + diff(beta)^2 / W))
  expect_error(.agls_log_W(beta[-1], W), "Inconsistent")
  for (joint in c(FALSE, TRUE)) {
    Z <- .agls_packed_design(X, cols, Q, beta[-1], joint)
    for (j in seq_along(cols)) {
      L <- X[, cols[[j]], drop = FALSE]
      expect_equal(Z[[j]], unname(cbind(rep(1, 10), if (joint) Q, L, L * beta[-1])))
    }
  }
})

test_that("matched fits share the regression filter and preserve next-step means", {
  set.seed(777)
  k <- 4L
  Y <- matrix(rpois(40 * k, 6), 40, k, dimnames = list(NULL, letters[1:k]))
  graph <- gls_graph(data.frame(name = letters[1:k]), diag(k)[, c(4, 1, 2, 3)])
  Q <- matrix(rep(-1:1, length.out = 40), 40)
  history <- log1p(rbind(rep(0, k), Y[-40, ]))
  tr <- 3:29
  for (ll in c("poisson", "nb")) for (model in c("GLS", "RE-GLS")) {
    cfg <- gls_adaptive_control(n_iter = 40, burn_mcmc = 20, thin = 2, n_chains = 2,
                                matched = model, likelihood = ll, level_discount = NULL, seed = 805, expanded = TRUE)
    run <- function(...) gls_fit_adaptive(Y, graph, Q, tr, lags = 1:2, history = history,
                                           control = cfg, max_workers = 1, ...)
    fit <- run()
    v <- fit$chains[[1]]
    par <- v$pars[1, ]
    expect_false(any(c("amps", "last") %in% names(v)))
    diag_fields <- gls_diagnostics(fit)$parameter
    expect_identical(all(c("sigma", "omega") %in% diag_fields), model == "RE-GLS")
    if (model == "GLS") {
      expect_true(all(v$pars[, c("sigma", "omega")] == 0))
    } else {
      expect_true(all(v$pars[, "sigma"] > 0 & v$pars[, "omega"] > 0 & v$pars[, "omega"] < 1))
    }
    # Rebuild the reference path using only the shared predictor.
    X <- fit$lags$X
    layout <- fit$layout
    H <- .agls_product(X, v$ell[1, ], layout)
    off <- sweep(.agls_product(X, v$b[1, layout$terms], layout), 2,
                 v$b[1, layout$intercept], "+") +
      Q %*% matrix(v$calendar[1, ], 1, k) + history * par[["history_slope"]]
    ref <- .gls_reference(Y[tr, ], H[tr, ], off[tr, ], par[["discount"]], c(0, 1), FALSE)
    expect_equal(unname(par[c("ref_m", "ref_C")]), c(ref$m, ref$C), tolerance = 1e-9)
    W <- (1 / par[["discount"]] - 1) * ref$C
    mu <- exp(off[30, ] + H[30, ] * tail(v$beta[1, ], 1) + H[30, ]^2 * W / 2)
    expect_equal(as.numeric(predict(fit, rows = 30, draws = 1)$mean), as.numeric(mu),
                 tolerance = 1e-9)
    if (ll == "nb") {
      path <- tempfile()
      run(checkpoint_dir = path, checkpoint_every = 10)
      resumed <- run(checkpoint_dir = path, checkpoint_every = 10, resume = TRUE)
      expect_identical(gls_load_draws(resumed)$chains[[1]]$pars, v$pars)
      expect_identical(predict(resumed, rows = 30:32), predict(fit, rows = 30:32))
    }
  }
})
