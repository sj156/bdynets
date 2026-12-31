# Independent quadrature, using stats::dnbinom without the filter's derivatives.
nb_normal_moments <- function(y, offset, loading, size) {
  z <- seq(-12, 12, by = .01)
  ll <- dnorm(z, log = TRUE)
  for (j in seq_along(y)) {
    rate <- exp(offset[j] + loading[j] * z)
    ll <- ll + dnbinom(y[j], size = size, mu = rate, log = TRUE)
  }
  wt <- exp(ll - max(ll))
  wt <- wt / sum(wt)
  m <- sum(wt * z)
  c(m, sum(wt * (z - m)^2))
}

test_that("matched NB updates the lag factor with the whole observed row", {
  filter <- get(".agls_filterMatched", asNamespace("bdynets"))
  y <- c(0, 19, 1218)
  offset <- log(c(2.5, 11, 1080))
  h <- c(.45, -.26, .035)
  b <- .23
  w <- c(.8, .12)
  set.seed(764)
  for (r in c(.65, 12.5, 280)) {
    out <- filter(rbind(offset, offset), rbind(y, y), diag(3), matrix(0, 2, 3),
                  numeric(2), rbind(h, h), b, w, numeric(2), 0, .25, size = r)
    p <- nb_normal_moments(y, offset + b * h, h * sqrt(w[1]), r)
    expect_equal(out$prior_m[2], b + sqrt(w[1]) * p[1], tolerance = 1e-8)
    expect_equal(out$prior_v[2], w[2] + w[1] * p[2], tolerance = 1e-8)
  }
})

test_that("matched NB EP agrees with exact conditioning on independent log rates", {
  filter <- get(".agls_filterMatched", asNamespace("bdynets"))
  set.seed(212)
  y <- c(3, 47)
  offset <- log(c(8, 29))
  h <- c(.35, -.25)
  b <- -.2
  w <- c(.6, .08)
  sigma <- .45
  omega <- .1
  # The correlated network innovations exactly cancel the negative
  # cross-covariance contributed by beta. Both log rates inform beta.
  rho <- -w[1] * prod(h) / sigma^2
  K <- diag(2)
  K[1, 2] <- K[2, 1] <- (rho - omega) / (1 - omega)
  V <- w[1] * tcrossprod(h) + sigma^2 * (omega + (1 - omega) * K)
  expect_lt(abs(V[1, 2]), 1e-12)
  sd_eta <- sqrt(diag(V))
  location <- offset + h * b - sigma^2 / 2
  gain <- w[1] * h / sd_eta
  for (r in c(2.3, 105)) {
    p <- vapply(1:2, function(j)
      nb_normal_moments(y[j], location[j], sd_eta[j], r), numeric(2))
    # Condition beta on both standardized log rates, then average that
    # conditional Gaussian under their independent NB-tilted laws.
    m <- b + sum(gain * p[1, ])
    v <- w[1] + sum(gain^2 * (p[2, ] - 1))
    out <- filter(rbind(offset, offset), rbind(y, y), K, matrix(0, 2, 2),
                  numeric(2), rbind(h, h), b, w, numeric(2), sigma, omega, size = r)
    expect_equal(out$prior_m[2], m, tolerance = 1e-8)
    expect_equal(out$prior_v[2], v + w[2], tolerance = 1e-8)
    expect_equal(unname(out$mean[1, ]), exp(offset + b * h + .5 * w[1] * h^2))
    expect_equal(unname(out$rate[1, ]), exp(location))
  }
})

test_that("NB forecasts draw counts using size and approach the Poisson filter", {
  filter <- get(".agls_filterMatched", asNamespace("bdynets"))
  i <- seq_len(6)
  y <- cbind(10 + i, 2 * i)
  a <- log(cbind(7 + i, 4 + i))
  h <- cbind(.12 * sin(i), -.15 * cos(i))
  K <- matrix(c(1, .35, .35, 1), 2)
  run <- function(s, r = Inf, observed = y) {
    set.seed(964)
    filter(a, observed, K, cbind(sin(i), cos(i)), cos(i), h, .13,
           rep(.25, 6), sin(2 * i), s, .3, size = r)
  }
  for (s in c(0, .28)) {
    nb <- run(s, 3.5)
    set.seed(964)
    expect_equal(nb$draw[1, 1], rnbinom(1, size = 3.5, mu = nb$rate[1, 1]))
    changed <- y
    changed[3:6, ] <- changed[3:6, ] + 16
    alt <- run(s, 3.5, changed)
    for (field in c("mean", "rate", "draw"))
      expect_identical(nb[[field]][1:3, ], alt[[field]][1:3, ])
    expect_gt(max(abs(nb$mean[4, ] - alt$mean[4, ])), 1e-6)
    limit <- run(s, 1e9)
    pois <- run(s)
    for (field in c("mean", "rate", "prior_m", "prior_v"))
      expect_equal(limit[[field]], pois[[field]], tolerance = 1e-6)
  }
  expect_error(run(0, 0))
  expect_error(run(.2, -2))
})

test_that("matched NB shrinkage restores exact draws and forecasts after interruption", {
  set.seed(731)
  n <- 32L
  x <- sample(12:70, n, replace = TRUE)
  Y <- cbind(a = x, b = x + 1, c = x + sample(1:4, n, replace = TRUE))
  graph <- bdynets::gls_graph(data.frame(name = letters[1:3]), diag(3)[, c(2, 3, 1)])
  calendar <- matrix(cos(seq_len(n)), n)
  history <- matrix(rnorm(3 * n), n)
  commit <- get(".gls_commit_chain", asNamespace("bdynets"))
  ids <- c(1L, 4L, 16L, 17L, 23L, 32L)
  for (method in c("GLS", "RE-GLS")) {
    cfg <- bdynets::gls_adaptive_control(
      n_iter = 24L, burn_mcmc = 8L, n_chains = 2L, seed = 191L,
      likelihood = "nb", nb_size_prior = "epinow2", matched = method,
      expanded = TRUE, work_prior = "adaptive", projected_scale = .3,
      innovation_reference = .95, dynamic_shrinkage = TRUE)
    fit <- function(path = NULL, resume = FALSE) {
      bdynets::gls_fit_adaptive(Y, graph, calendar, 2:26, history = history,
        control = cfg, checkpoint_dir = path, checkpoint_every = 4L,
        max_workers = 1L, resume = resume)
    }
    mem <- fit()
    path <- tempfile("matched-nb-")
    interrupt <- function(record, dir) {
      commit(record, dir)
      if (record$chain_id == 2L && record$iteration == 12L) stop("NB interruption")
    }
    expect_error(testthat::with_mocked_bindings(fit(path),
      .gls_commit_chain = interrupt, .package = "bdynets"), "NB interruption")
    resumed <- fit(path, TRUE)
    saved <- bdynets::gls_load_draws(resumed)$chains
    for (j in seq_along(saved)) {
      for (field in c("pars", "b", "ell", "beta", "calendar"))
        expect_identical(saved[[j]][[field]], mem$chains[[j]][[field]])
      expect_lte(max(resumed$chains[[j]]$draw_chunks$sizes), 4L)
    }
    pars <- do.call(rbind, lapply(saved, function(z) z$pars))
    expect_true(all(is.finite(pars[, "nb_size"]) & pars[, "nb_size"] > 0))
    expect_gt(sd(pars[, "nb_size"]), 0)
    expect_true(all(pars[, "loading_scale"] > 0 & pars[, "loading_scale"] <= .25))
    forecast <- function(f, seed = 552L) {
      predict(f, rows = c(28L, 30L, 32L), draws = ids, seed = seed,
              max_workers = 1L, rate_moments = TRUE)
    }
    p <- forecast(resumed)
    expect_identical(p, forecast(mem))
    expect_identical(p$mean, forecast(mem, 553L)$mean)
    expect_identical(p$draws, ids)
    expect_equal(unname(p$nb_size), unname(pars[ids, "nb_size"]))
    expect_true(all(is.finite(p$lambda) & p$lambda > 0))
    expect_true(all(is.finite(p$y) & p$y >= 0 & p$y == floor(p$y)))
    rm <- p$rate_moments
    expect_identical(dim(rm$location), dim(p$lambda))
    expect_identical(dim(rm$variance), dim(p$lambda))
    expect_true(all(is.finite(unlist(rm))) && all(rm$variance >= 0))
    mu <- exp(rm$location + rm$variance / 2)
    expect_equal(unname(p$mean), unname(apply(mu, 1:2, mean)), tolerance = 1e-10)
    expect_equal(unname(rm$max_share), unname(apply(mu, 1:2, max) /
      apply(mu, 1:2, sum)), tolerance = 1e-10)
    for (j in 1:2) {
      ix <- (ids - 1L) %/% 16L + 1L == j
      expect_equal(unname(rm$chain_mean[, , j]),
                   unname(apply(mu[, , ix], 1:2, mean)), tolerance = 1e-10)
    }
    # Rows 27, 29 and 31 are assimilated even though omitted from output.
    # Altering the current outcome or later observations cannot change it.
    other <- mem
    other$Y[30:32, ] <- other$Y[30:32, ] + 17
    q <- forecast(other)
    expect_identical(p$mean[1:2, ], q$mean[1:2, ])
    for (field in c("lambda", "y"))
      expect_identical(p[[field]][1:2, , ], q[[field]][1:2, , ])
    # Verify log predictive mass using NB size from the same draw as each rate.
    sm <- bdynets::gls_forecast_summary(p, Y)
    cell <- dnbinom(Y[28, 1], size = pars[ids, "nb_size"], mu = p$lambda[1, 1, ])
    expect_equal(sm$log_score[1], log(mean(cell)), tolerance = 1e-10)
  }
})
