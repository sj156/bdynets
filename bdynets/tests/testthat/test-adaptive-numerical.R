test_that("extreme upper-tail scales retain a finite uniform slice bracket", {
  q <- 6.625245
  expect_identical(stats::pnorm(q / .1, lower.tail = FALSE), 0)
  set.seed(7231)
  u <- .agls_tail_move(q, .1, function(v) if (abs(v - q) < .001) 0 else -Inf, 1)
  expect_true(is.finite(u) && abs(u - q) < .001 && u != q)

  # At ordinary scales, replay the same uniform probabilities directly.
  q <- .68
  ll <- function(v) -1e4 * (v - q)^2
  prob <- stats::pnorm(q / .1, lower.tail = FALSE)
  from_prob <- function(z) .1 * stats::qnorm(z, lower.tail = FALSE)
  set.seed(342)
  expected <- from_prob(.agls_slice(prob, function(z) ll(from_prob(z)), 0, .5))
  set.seed(342)
  expect_equal(.agls_tail_move(q, .1, ll, 1), expected, tolerance = 1.e-10)
})

test_that("extreme Poisson curvatures preserve the prior and finite current state", {
  # For this rank-one design the rounded Gram matrix loses both unit diagonals.
  x <- matrix(1, 1, 2)
  set.seed(791)
  ans <- .agls_regMoves(list(x), matrix(0), matrix(48), c(1, 1), c(0, 0), Inf, .9)
  expect_true(all(is.finite(ans$b)) && ans$acc %in% c(0, 1))
  # An overflowing *trial* rate rejects the trial, not the fit.
  ans <- .agls_regMoves(list(x), matrix(1e6), matrix(0), c(1, 1), c(0, 0), Inf, 1)
  expect_identical(ans$b, c(0, 0))
  expect_equal(ans$acc, 0)
  expect_error(.agls_regMoves(list(x), matrix(0), matrix(800), c(1, 1), c(0, 0), Inf, 1),
               "current regression state")
  group <- .agls_pairMove(list(x), matrix(0), matrix(48), c(1L, 1L), .2, .3,
                          list(b = c(0, 0), lambda = 1))
  expect_true(all(is.finite(unlist(group))))
})

test_that("pair proposals respect variable receiver dictionaries and membership", {
  set.seed(18)
  x <- list(matrix(rnorm(14), 7, 2), matrix(rnorm(28), 7, 4))
  y <- matrix(rpois(14, 2), 7, 2)
  fn <- function(group, scales, lambda) {
    set.seed(153)
    .agls_pairMove(x, y, matrix(0, 7, 2), as.integer(group), scales,
                   .22, list(b = rep(.1, 6), lambda = lambda))
  }
  s <- c(.1, .3, .5)
  lambda <- c(.9, .4, 1.1)
  out <- fn(c(1,1,2,3,2,3), s, lambda)
  expect_true(all(is.finite(unlist(out))))
  ix <- c(2,3,1)
  reordered <- fn(c(3,3,1,2,1,2), s[ix], lambda[ix])
  expect_equal(reordered$b, out$b)
  expect_equal(reordered$lambda, out$lambda[ix])
  expect_equal(reordered$acc, out$acc)
  expect_error(fn(c(1,2,1,3,2,3), s, lambda), "crosses receivers")
  expect_error(fn(c(1,1,2,2,2,3), s, lambda), "invalid static/loading pair")
})
