adaptive_fixture <- function() {
  set.seed(17)
  A <- matrix(0, 4, 4)
  A[cbind(2:4, 1:3)] <- 1
  Y <- matrix(rpois(96, 3), 24, 4, dimnames = list(NULL, letters[1:4]))
  list(Y = Y, graph = gls_graph(data.frame(name = colnames(Y)), A),
       train_rows = 2:17, control = gls_adaptive_control(matched = NULL, n_iter = 88, burn_mcmc = 8,
                                                        n_chains = 2, seed = 991))
}

test_that("graph calibration respects direction and separates both lag scales", {
  d <- adaptive_fixture()
  d$graph_scores <- matrix(1:16, 4)
  fit <- do.call(gls_fit_adaptive, d)
  g <- fit$graph
  f <- g$feature[!g$own]
  score <- with(g$pairs, d$graph_scores[cbind(target, source)])[!g$own]
  expect_equal(f, (score - mean(score))/sqrt(mean((score - mean(score))^2)))
  expect_equal(g$feature[g$own], rep(0, 4))
  expect_equal(g$contrast, "90/10")
  expect_equal(exp(-g$rate * log(5) / g$delta), .05)
  expect_equal(unname(g$K %*% g$precision), diag(4))
  expect_true(all(fit$chains[[1]]$pars[, c("tau", "tau_own", "chi")] > 0))
  expect_true(any(fit$chains[[1]]$pars[, "tau"] != fit$chains[[1]]$pars[, "tau_own"]))
  one <- matrix(0, 4, 4)
  one[2, 1] <- 1
  sparse <- .agls_graph(d$graph, letters[1:4], one, TRUE)
  expect_equal(sparse$contrast, "high/low")
  expect_equal(exp(-sparse$rate * log(5) / sparse$delta), .05)
  d$control$graph_weighting <- FALSE
  plain <- do.call(gls_fit_adaptive, d)
  expect_equal(plain$graph$K, g$K)
  expect_true(all(plain$chains[[1]]$pars[, "chi"] == 0))
  d$graph_scores[] <- 1
  d$control$graph_weighting <- TRUE
  expect_identical(do.call(gls_fit_adaptive, d)$chains[[1]]$pars, plain$chains[[1]]$pars)
  expect_false("chi" %in% gls_diagnostics(plain)$parameter)
})

test_that("training and all rolling one-step inputs respect forecast origins", {
  d <- adaptive_fixture()
  a <- do.call(gls_fit_adaptive, d)
  d$Y[21:24, ] <- d$Y[21:24, ] + 10
  b <- do.call(gls_fit_adaptive, d)
  expect_identical(a$chains[[2]]$b, b$chains[[2]]$b)
  x <- predict(a)
  z <- predict(b, rows = 21L)
  expect_equal(z$mean, x$mean[4, , drop = FALSE])
  expect_equal(z$lambda, x$lambda[4, , , drop = FALSE])
  expect_equal(z$y, x$y[4, , , drop = FALSE])
  expect_equal(dim(x$lambda), c(7, 4, 160))
  expect_equal(predict(a, draws = c(2, 95))$y, x$y[, , c(2, 95)])
  expect_true(is.finite(gls_score(z, b$Y)$LogScore))
  expect_equal(gls_score(z, b$Y)$MAECount, mean(abs(z$mean - b$Y[z$rows, ])))
  expect_equal(gls_forecast_summary(x, a$Y)$mean_intensity, c(x$mean))
  expect_equal(nrow(gls_forecast_summary(x, a$Y)), 28L)
  expect_true(all(is.finite(predict(a, rows = 25, draws = 2)$mean)))
  # Direct integration over the three Gaussian innovations for draw one.
  h <- a$chains[[1]]
  v <- h$pars[1, ]
  X <- a$lags$X[18, ]
  H <- c(X %*% matrix(h$ell[1, ], 4))
  P <- diag(4) - 1/4
  D <- diag(h$amps[1, ])
  eta <- c(c(1, X) %*% matrix(h$b[1, ], ncol = 4)) +
    H * tail(h$beta[1, ], 1) + v["phi"] * v["h_last"] + v["rho"] * c(P %*% D %*% h$last[1, ])
  variance <- (1/v["discount"] - 1) * v["ref_C"] * H^2 + v["q"]^2 +
    (1 - v["rho"]^2) * diag(P %*% D %*% a$graph$K %*% D %*% P)
  expect_equal(c(predict(a, rows = 18L, draws = 1)$mean), exp(eta + variance/2))
})

test_that("amplitude screens include time variation and exclude beta zero", {
  fit <- do.call(gls_fit_adaptive, adaptive_fixture())
  h <- fit$chains[[1L]]
  b <- matrix(h$b[1, ], ncol = 4)[-1, ]
  slopes <- outer(h$beta[1, -1], h$ell[1, ]) + rep(c(b), each = 16)
  expect_equal(h$amplitude[1, ], sqrt(colMeans(slopes^2)))
  expect_equal(gls_screen(fit)$posterior_amplitude, colMeans(fit$amplitude))
  expect_true(any(rowMeans(matrix(h$ell[1, ], 4)) != 0))
  diag <- summary(fit)
  expect_equal(diag$Rhat[diag$parameter == "rho"],
               posterior::rhat(do.call(cbind, lapply(fit$chains, function(x) x$pars[, "rho"]))))
})

test_that("calendar and NB draws stay paired through disk and memory workflows", {
  d <- adaptive_fixture()
  d$covariates <- cbind(sin(1:24), cos(1:24))
  d$control <- gls_adaptive_control(n_iter = 16, burn_mcmc = 5, thin = 2,
                                    n_chains = 2, likelihood = "nb")
  fit <- do.call(gls_fit_adaptive, d)
  expect_equal(dim(fit$chains[[1]]$calendar), c(5, 8))
  expect_true(all(is.na(gls_diagnostics(fit)$Rhat)))
  ids <- c(1L, 3L, 8L)
  x <- predict(fit, draws = ids)
  expect_equal(x$nb_size, do.call(rbind, lapply(fit$chains, "[[", "pars"))[ids, "nb_size"])
  expect_true(all(x$nb_size > 0))
  expect_true(all(is.finite(gls_forecast_summary(x, d$Y)$log_score)))
  expect_error(predict(fit, rows = 25L), "next_covariates")
  expect_equal(dim(predict(fit, rows = 25L, next_covariates = c(0, 1))$mean), c(1, 4))
  d$checkpoint_dir <- tempfile()
  d$checkpoint_every <- 4
  disk <- do.call(gls_fit_adaptive, d)
  expect_identical(predict(disk, draws = ids), x)
  expect_gls_screens_equal(gls_screen(disk), gls_screen(fit))
  expect_identical(gls_diagnostics(disk), gls_diagnostics(fit))
  expect_error(do.call(gls_fit_adaptive, d), "already exists")
  d$resume <- TRUE
  resumed <- gls_load_draws(do.call(gls_fit_adaptive, d))
  expect_identical(resumed$amplitude, fit$amplitude)
  expect_identical(resumed$chains[[2]]$pars, fit$chains[[2]]$pars)
  d$Y[3, 2] <- 100
  expect_error(do.call(gls_fit_adaptive, d), "differ")
})

test_that("validate histories, warm-up and fixed graph designs", {
  d <- adaptive_fixture()
  expect_error(gls_adaptive_control(matched = NULL, n_iter = 6, center_sweeps = 4), "center_sweeps")
  expect_error(gls_adaptive_control(likelihood = "poisson", nb_size_prior = "kowal"), "conflicts")
  expect_error(gls_adaptive_control(discount_grid = 1), "discount_grid")
  expect_error(gls_fit_adaptive(d$Y, d$graph, train_rows = 1:10), "pre_history")
  expect_error(gls_fit_adaptive(d$Y[, 4:1], d$graph), "series order")
  expect_error(gls_fit_adaptive(d$Y, d$graph, train_rows = c(2:5, 8)), "consecutive")
  cfg <- gls_adaptive_control(n_iter = 6, n_chains = 1, discount_grid = .99,
                              center_sweeps = 0, interweave = FALSE)
  fit <- gls_fit_adaptive(matrix(0, 3, 4), d$graph, pre_history = matrix(0, 1, 4), control = cfg)
  expect_true(all(is.finite(fit$chains[[1]]$pars)))
  expect_true(all(is.finite(predict(fit)$mean)))
  expect_error(predict(fit, rows = 2), "rows")
  expect_false("discount" %in% summary(fit)$parameter)
  expect_identical(gls_control(baseline_pooling = "adaptive")$baseline_pooling, "adaptive")
})

test_that("interrupted NB chains resume at their exact saved RNG state", {
  d <- adaptive_fixture()
  d$control <- gls_adaptive_control(n_iter = 18, burn_mcmc = 6, thin = 2, n_chains = 1,
                                    likelihood = "nb", progress_every = 5)
  d$covariates <- matrix(sin(1:24))
  reference <- suppressMessages(do.call(gls_fit_adaptive, d))
  d$checkpoint_dir <- tempfile()
  d$checkpoint_every <- 4L
  interrupt <- function(cnd) {
    if (grepl("sweep 15 ", conditionMessage(cnd))) stop("test interruption")
    invokeRestart("muffleMessage")
  }
  expect_error(withCallingHandlers(do.call(gls_fit_adaptive, d), message = interrupt),
               "test interruption")
  d$resume <- TRUE
  fit <- gls_load_draws(suppressMessages(do.call(gls_fit_adaptive, d)))
  expect_identical(fit$chains[[1]]$pars, reference$chains[[1]]$pars)
  expect_identical(predict(fit), predict(reference))
})
