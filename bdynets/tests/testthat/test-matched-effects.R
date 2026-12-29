test_that("RE-GLS returns a fresh finite state without changing its inputs", {
  set.seed(411)
  args <- list(y = matrix(c(1, 5, 0, 9), 2), fixed = matrix(log(3), 2, 2),
               h = c(.2, -.1), f = matrix(c(.1, .4, -.3, .2), 2),
               precision = solve(matrix(c(1, .3, .3, 1), 2)),
               sigma = .2, omega = .4, sigma0 = log(2) / qnorm(.975))
  before <- unserialize(serialize(args, NULL))
  draw <- do.call(.agls_matched_effects, args)
  expect_identical(args, before)
  expect_false(identical(draw$h, args$h))
  expect_false(identical(draw$f, args$f))
  expect_true(all(is.finite(unlist(draw))))
  expect_true(draw$sigma > 0 && draw$omega > 0 && draw$omega < 1)
})

test_that("RE-GLS preserves the joint prior under negligible Poisson exposure", {
  set.seed(912)
  n <- 6000L
  sigma0 <- log(2) / qnorm(.975)
  K <- matrix(c(1, .35, .35, 1), 2)
  Q <- solve(K)
  y <- matrix(0, 1, 2)
  fixed <- matrix(-500, 1, 2)
  # Independent prior starts avoid dependence between Monte Carlo replicates.
  f <- matrix(rnorm(2 * n), n, 2) %*% chol(K)
  draws <- vapply(seq_len(n), function(i) {
    z <- .agls_matched_effects(y, fixed, rnorm(1), f[i, , drop = FALSE],
                               Q, abs(rnorm(1, sd = sigma0)), runif(1), sigma0)
    c(z$sigma, z$omega, z$h, z$f)
  }, numeric(5))
  # Absolute tolerances exceed six standard errors for each prior moment.
  expect_lt(abs(mean(draws[1, ]) - sigma0 * sqrt(2 / pi)), .02)
  expect_lt(abs(mean(draws[2, ]) - .5), .03)
  expect_lt(abs(mean(draws[3, ]^2) - 1), .12)
  expect_lt(abs(mean(draws[4, ] * draws[5, ]) - K[1, 2]), .10)
})
