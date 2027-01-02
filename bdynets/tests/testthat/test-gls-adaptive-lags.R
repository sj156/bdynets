# Counts on a complete calendar, with optional gaps in the response panel.
# Lags are in calendar units and are deliberately passed in reverse order.
adaptive_lag_fixture <- function(gaps = TRUE, change = NULL, extra = FALSE) {
  set.seed(134)
  raw <- matrix(rpois(72, 4), 24, 3, dimnames = list(NULL, letters[1:3]))
  rows <- if (gaps) c(4:8, 11:16, 19:22) else 4:18
  if (extra) rows <- c(rows, if (gaps) 24L else 19L)
  if (!is.null(change)) raw[rows[change]:24, ] <- raw[rows[change]:24, ] + 2
  lagged <- function(h) raw[rows - h, , drop = FALSE]
  history <- log1p((lagged(1) + lagged(2) + lagged(3)) / 3)
  history <- history - mean(history[1:10, ])
  A <- matrix(0, 3, 3)
  A[cbind(c(2, 3), c(1, 2))] <- 1
  pairs <- data.frame(target = c(3, 2, 1, 2, 2, 3),
                      source = c(3, 3, 1, 2, 1, 2),
                      lag = c(3, 3, 1, 1, 3, 1))
  list(Y = raw[rows, ], graph = gls_graph(data.frame(name = letters[1:3]), A),
       covariates = cbind(sin(rows), cos(rows)), history = history,
       train_rows = 1:10, pairs = pairs, lag_counts = list("3" = lagged(3), "1" = lagged(1)),
       control = gls_adaptive_control(matched = NULL, n_iter = 12, burn_mcmc = 6, thin = 2,
                                      n_chains = 1, seed = 931, likelihood = "nb"))
}

test_that("heterogeneous lag sets use calendar time and receiver-specific coefficients", {
  d <- adaptive_lag_fixture()
  f <- do.call(gls_fit_adaptive, d)
  expect_false(f$layout$dense)
  expect_identical(f$pairs$target, c(1L, 2L, 2L, 2L, 3L, 3L))
  expect_identical(f$pairs$source, c(1L, 2L, 1L, 3L, 2L, 3L))
  expect_identical(f$pairs$lag, c(1L, 1L, 3L, 3L, 1L, 3L))
  expect_identical(f$pairs$predictor, c(1L, 2L, 4L, 6L, 2L, 6L))
  expect_identical(f$layout$intercept, c(1L, 3L, 7L))
  expect_identical(f$layout$terms, c(2L, 4L, 5L, 6L, 8L, 9L))
  expect_identical(f$lags$lags, c(1L, 3L))
  raw <- log1p(cbind(d$lag_counts[["1"]], d$lag_counts[["3"]]))
  tr <- raw[1:10, ]
  X <- scale(raw, center = colMeans(tr), scale = apply(tr, 2, sd))
  expect_equal(c(f$lags$X), c(X))
  # A skip occurs just after the first forecast. Lag one comes from a day
  # outside the response panel, and lag three from the preceding response.
  expect_false(identical(d$lag_counts[["1"]][12, ], d$Y[11, ]))
  expect_equal(d$lag_counts[["3"]][12, ], d$Y[11, ])
  expect_true("history_slope" %in% gls_diagnostics(f)$parameter)
  h <- f$chains[[1]]
  v <- h$pars[1, ]
  expect_true(is.finite(v["history_slope"]))
  # Reconstruct the first forecast independently of the sparse product helper.
  z <- X[11, ]
  product <- function(a) c(z[1] * a[1], sum(z[c(2, 4, 6)] * a[2:4]),
                            sum(z[c(2, 6)] * a[5:6]))
  H <- product(h$ell[1, ])
  b <- h$b[1, ]
  baseline <- b[c(1, 3, 7)] + product(b[c(2, 4, 5, 6, 8, 9)]) +
    c(d$covariates[11, ] %*% matrix(h$calendar[1, ], 2, 3)) +
    d$history[11, ] * v["history_slope"]
  P <- diag(3) - 1/3
  D <- diag(h$amps[1, ])
  eta <- baseline + H * tail(h$beta[1, ], 1) + v["phi"] * v["h_last"] +
    v["rho"] * c(P %*% D %*% h$last[1, ])
  variance <- (1/v["discount"] - 1) * v["ref_C"] * H^2 + v["q"]^2 +
    (1 - v["rho"]^2) * diag(P %*% D %*% f$graph$K %*% D %*% P)
  pr <- predict(f, rows = 11, draws = 1)
  expect_equal(c(pr$mean), unname(exp(eta + variance/2)))
  expect_equal(pr$nb_size, unname(v["nb_size"]))
})

test_that("implicit consecutive lags and named raw blocks give the same posterior", {
  d <- adaptive_lag_fixture(gaps = FALSE)
  aligned <- do.call(gls_fit_adaptive, d)
  d$pre_history <- d$lag_counts[["3"]][1:3, ]
  d$lag_counts <- NULL
  implicit <- do.call(gls_fit_adaptive, d)
  expect_false(implicit$lags$aligned)
  expect_equal(unname(implicit$lags$X), unname(aligned$lags$X))
  expect_identical(implicit$chains[[1]]$pars, aligned$chains[[1]]$pars)
  expect_identical(predict(implicit), predict(aligned))
  more <- adaptive_lag_fixture(gaps = FALSE, extra = TRUE)
  next_value <- function(f, z = NULL) {
    predict(f, rows = 16, next_covariates = more$covariates[16, ],
            next_history = more$history[16, ], next_lag_counts = z)
  }
  z <- lapply(more$lag_counts, function(x) x[16, ])
  expect_identical(next_value(implicit), next_value(aligned, z))
  # The full dictionary also accepts an explicit lag vector.
  d$pairs <- NULL
  d$lags <- c(1L, 3L)
  all <- do.call(gls_fit_adaptive, d)
  expect_equal(nrow(all$pairs), 18L)
  expect_equal(all$lags$X, implicit$lags$X)
})

test_that("rolling lag and history forecasts use only information available at origin", {
  f <- do.call(gls_fit_adaptive, adaptive_lag_fixture())
  changed <- do.call(gls_fit_adaptive, adaptive_lag_fixture(change = 13))
  expect_identical(f$chains[[1]]$pars, changed$chains[[1]]$pars)
  expect_identical(f$chains[[1]]$b, changed$chains[[1]]$b)
  a <- predict(f)
  b <- predict(changed)
  expect_identical(a$lambda[1:3, , ], b$lambda[1:3, , ])
  expect_identical(a$y[1:3, , ], b$y[1:3, , ])
  expect_identical(a$mean[1:3, ], b$mean[1:3, ])
  expect_gt(max(abs(a$mean[4:5, ] - b$mean[4:5, ])), 0)
  # Skip held-out responses in the requested output, but assimilate them.
  expect_identical(predict(f, rows = 13)$lambda, a$lambda[3, , , drop = FALSE])
  more <- adaptive_lag_fixture(extra = TRUE)
  q <- more$covariates[16, ]
  z <- lapply(more$lag_counts, function(x) x[16, ])
  # An unmodelled day now lies between the final response and this forecast.
  expect_false(identical(z[["1"]], f$Y[15, ]))
  history <- more$history[16, ]
  next_row <- function(lags = NULL, h = NULL)
    predict(f, rows = 16, next_covariates = q, next_lag_counts = lags, next_history = h)
  expect_error(next_row(), "next_lag_counts")
  expect_error(next_row(z), "next_history")
  expect_error(next_row(z, rev(history)), "next_history")
  expect_error(next_row(z[1], history), "next_lag_counts")
  bad <- z
  bad[["1"]] <- rev(bad[["1"]])
  expect_error(next_row(bad, history), "next_lag_counts")
  bad <- z
  bad[["3"]][1] <- 1.5
  expect_error(next_row(bad, history), "next_lag_counts")
  extended <- do.call(gls_fit_adaptive, more)
  expect_identical(next_row(z, history), predict(extended, rows = 16))
  expect_identical(next_row(z, history), next_row(rev(z), history))
})

test_that("receiver history is available without shared calendar covariates", {
  d <- adaptive_lag_fixture()
  d$covariates <- NULL
  d$control <- gls_adaptive_control(n_iter = 8L, n_chains = 1L, expanded = FALSE)
  f <- do.call(gls_fit_adaptive, d)
  a <- predict(f, rows = 11L, draws = 1L)
  f$history[11, 2] <- f$history[11, 2] + 0.5
  b <- predict(f, rows = 11L, draws = 1L)
  slope <- unname(f$chains[[1]]$pars[1, "history_slope"])
  expect_equal(c(b$mean / a$mean), c(1, exp(0.5 * slope), 1))
})

test_that("invalid adaptive dictionaries and misaligned inputs are rejected", {
  d <- adaptive_lag_fixture()
  fit <- function(...) {
    opt <- list(...)
    args <- d
    args[names(opt)] <- opt
    do.call(gls_fit_adaptive, args)
  }
  expect_error(fit(lags = 1:3), "pairs or lags")
  expect_error(fit(pairs = rbind(d$pairs, d$pairs[1, ])), "Duplicate")
  expect_error(fit(pairs = subset(d$pairs, target != 3)), "every receiver")
  expect_error(fit(pairs = transform(d$pairs, lag = lag/2)), "lag")
  expect_error(fit(pairs = transform(d$pairs, source = source + 2)), "source")
  expect_error(fit(history = d$history[, 3:1]), "history")
  expect_error(fit(history = d$history[-1, ]), "history")
  expect_error(fit(pre_history = d$Y[1:3, ]), "only one")
  d$lag_counts <- unname(d$lag_counts)
  expect_error(fit(), "lag_counts")
  names(d$lag_counts) <- c("3", "1")
  d$lag_counts[["1"]] <- d$lag_counts[["1"]][, 3:1]
  expect_error(fit(), "lag_counts")
  d$lag_counts[["1"]] <- d$Y
  d$lag_counts[["3"]][1] <- -1
  expect_error(fit(), "lag_counts")
})

test_that("sparse lag and history chains resume deterministically after interruption", {
  d <- adaptive_lag_fixture()
  d$control$progress_every <- 1L
  reference <- suppressMessages(do.call(gls_fit_adaptive, d))
  d$checkpoint_dir <- tempfile()
  d$checkpoint_every <- 4L
  interrupt <- function(cnd) {
    if (grepl("sweep 10 ", conditionMessage(cnd))) stop("lag test interruption")
    invokeRestart("muffleMessage")
  }
  expect_error(withCallingHandlers(do.call(gls_fit_adaptive, d), message = interrupt),
               "lag test interruption")
  d$resume <- TRUE
  disk <- suppressMessages(do.call(gls_fit_adaptive, d))
  expect_identical(predict(disk), predict(reference))
  loaded <- gls_load_draws(disk)
  for (field in c("pars", "b", "ell", "calendar", "beta"))
    expect_identical(loaded$chains[[1]][[field]], reference$chains[[1]][[field]])
  changed <- d
  changed$lag_counts[["3"]][4, 1] <- changed$lag_counts[["3"]][4, 1] + 1
  expect_error(do.call(gls_fit_adaptive, changed), "differ")
  d$history[3, 1] <- d$history[3, 1] + 1
  expect_error(do.call(gls_fit_adaptive, d), "differ")
})
