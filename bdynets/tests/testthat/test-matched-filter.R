test_that("matched GLS projects the whole Poisson row and agrees at zero RE variance", {
  set.seed(92)
  a <- log(c(1200, 800))
  h <- c(-.014, .005)
  y <- c(1312, 791)
  step <- function(s, w) {
    z <- .agls_filterMatched(rbind(a, a), rbind(y, y), diag(2), matrix(0, 2, 2),
                             numeric(2), rbind(h, h), 0, c(1, .1), numeric(2), s, w)
    c(z$prior_m[2], z$prior_v[2] - .1)
  }
  # Direct integration of beta under N(0,1) and the first row's log likelihood.
  u <- seq(-12, 12, by = .01)
  lp <- -.5 * u^2 + u * sum(y * h) - colSums(exp(a + outer(h, u)))
  p <- exp(lp - max(lp))
  p <- p / sum(p)
  m <- sum(p * u)
  z <- step(0, 0)
  expect_equal(z, c(m, sum(p * (u - m)^2)), tolerance = 1e-9)
  expect_identical(step(0, .75), z)
  expect_equal(step(1e-10, .75), z, tolerance = 1e-9)
})

test_that("RE-GLS assimilates correlated Poisson log rates with the mean correction", {
  set.seed(808)
  K <- matrix(c(1, .4, .4, 1), 2)
  a <- log(c(4, 35))
  h <- c(-.05, .09)
  y <- c(1, 46)
  s <- .34
  # Independently integrate both standardized effects at each beta grid point.
  x <- seq(-10, 10, by = .1)
  u <- seq(-9, 9, by = .125)
  likelihood <- function(j) {
    eta <- a[j] - .5 * s^2 + outer(s * u, x * h[j], "+")
    dpois(y[j], exp(eta))
  }
  for (w in c(0, .85)) {
    rho <- w + (1 - w) * K[1, 2]
    Q <- outer(u^2, u^2, "+") - 2 * rho * tcrossprod(u)
    density <- exp(-.5 * Q / (1 - rho^2))
    p <- dnorm(x) * colSums(likelihood(1) * (density %*% likelihood(2)))
    p <- p / sum(p)
    m <- sum(p * x)
    z <- .agls_filterMatched(rbind(a, a), rbind(y, y), K, matrix(0, 2, 2),
                             numeric(2), rbind(h, h), 0, c(1, .1), numeric(2), s, w)
    # Expectation propagation is approximate when more than one site is active.
    expect_lt(abs(z$prior_m[2] - m), .001)
    expect_lt(abs(z$prior_v[2] - .1 - sum(p * (x - m)^2)), .001)
  }
})

test_that("Poisson forecasts carry state uncertainty and assimilate each count causally", {
  t <- seq_len(8)
  Y <- cbind(t %% 3, t %% 5)
  off <- log(cbind(1 + t / 8, 4 - t / 8))
  H <- cbind(.2 + t / 10, -.4 + t / 12)
  W <- .02 * t
  K <- matrix(c(1, .4, .4, 1), 2)
  noise <- cbind(cos(t), sin(t))
  level <- (t - 4) / 3
  factor <- cos(2 * t)
  forecast <- function(y, s, h = H) {
    set.seed(461)
    .agls_filterMatched(off, y, K, noise, level, h, .25, W, factor, s, .3)
  }
  changed <- Y
  changed[4, ] <- changed[4, ] + 12
  for (s in c(0, .45)) {
    z <- forecast(Y, s)
    v <- forecast(changed, s)
    for (nm in c("mean", "rate", "draw"))
      expect_identical(z[[nm]][1:4, ], v[[nm]][1:4, ])
    expect_gt(max(abs(z$mean[5, ] - v$mean[5, ])), .0001)
    expect_true(all(z$prior_v[-1] > W[-1]))
    eta <- off + H * z$prior_m
    expect_equal(z$mean, exp(eta + .5 * H^2 * z$prior_v), tolerance = 1e-10)
    u <- s * (sqrt(.3) * level + sqrt(.7) * noise)
    rate <- exp(eta + H * (factor * sqrt(z$prior_v)) + u - .5 * s^2)
    expect_equal(z$rate, rate, tolerance = 1e-10)
    flat <- forecast(Y, s, 0 * H)
    expect_equal(flat$prior_v, cumsum(W))
    expect_equal(flat$prior_m, rep(.25, length(t)))
  }
})
