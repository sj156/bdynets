matched_forecast_inputs <- function() {
  t <- seq_len(8L)
  list(off = log(cbind(1 + t / 8, 4 - t / 8)),
       Y = cbind(t %% 3, t %% 5),
       precision = solve(matrix(c(1, .4, .4, 1), 2L)),
       noise = cbind(cos(t), sin(t)), level_noise = (t - 4) / 3,
       H = cbind(.2 + t / 10, -.4 + t / 12),
       beta0 = .25, W = .02 * t, beta_noise = cos(2 * t),
       sigma = .45, omega = .3, size = 6)
}

test_that("matched rolling rates preserve the mean under both observation laws", {
  set.seed(813)
  x <- matched_forecast_inputs()
  eta <- x$off[1, ] + x$H[1, ] * x$beta0
  loading <- x$H[1, ] * sqrt(x$W[1])
  # Only the factor innovation contributes to the integrated log mean.
  mu <- exp(eta + loading^2 / 2)
  for (size in c(Inf, 6)) for (sigma in c(0, .45)) for (omega in c(0, .3, 1)) {
    x$size <- size
    x$sigma <- sigma
    x$omega <- omega
    p <- do.call(.agls_rollingMatched, x)
    u <- sigma * (sqrt(omega) * x$level_noise[1] + sqrt(1 - omega) * x$noise[1, ])
    rate <- exp(eta + loading * x$beta_noise[1] + u - sigma^2 / 2)
    expect_equal(p$mean[1, ], mu, tolerance = 1e-12)
    expect_equal(p$rate[1, ], rate, tolerance = 1e-12)
  }
})

test_that("matched forecasts assimilate a response only after predicting its row", {
  x <- matched_forecast_inputs()
  for (size in c(Inf, 6)) for (sigma in c(0, .45)) {
    x$size <- size
    x$sigma <- sigma
    changed <- x
    changed$Y[6:8, 1] <- 100
    set.seed(821)
    p <- do.call(.agls_rollingMatched, x)
    set.seed(821)
    q <- do.call(.agls_rollingMatched, changed)
    for (field in c("mean", "rate", "draw"))
      expect_identical(p[[field]][1:6, ], q[[field]][1:6, ])
    expect_false(identical(p$mean[7, ], q$mean[7, ]))
  }
})

test_that("F = 0 gives fresh graph and common effects at every forecast origin", {
  set.seed(831)
  x <- matched_forecast_inputs()
  # Removing the factor loadings isolates temporal carryover in the level.
  x$H[] <- 0
  x$Y[1:3, ] <- 50
  p <- do.call(.agls_rollingMatched, x)
  u <- x$sigma * (sqrt(x$omega) * x$level_noise + sqrt(1 - x$omega) * x$noise)
  expect_equal(p$mean, exp(x$off), tolerance = 1e-12)
  expect_equal(p$rate, exp(x$off + u - x$sigma^2 / 2), tolerance = 1e-12)
})
