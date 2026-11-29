# Dense joint distribution for (b_0, ..., b_T, vec(response)).
dense_discount_gaussian <- function(response, H, omega, W) {
  nt <- nrow(response)
  time <- rep(seq_len(nt), ncol(response))
  design <- matrix(0, length(response), nt + 1L)
  design[cbind(seq_along(response), time + 1L)] <- as.numeric(H)
  variance <- 1 + c(0, cumsum(W))
  prior <- outer(variance, variance, pmin)
  cross <- prior %*% t(design)
  marginal <- design %*% cross + diag(1 / as.numeric(omega), length(response))
  response <- as.numeric(response)
  list(log_likelihood = -.5 * (as.numeric(determinant(marginal, logarithm = TRUE)$modulus) +
         drop(crossprod(response, solve(marginal, response)))),
       mean = drop(cross %*% solve(marginal, response)),
       covariance = prior - cross %*% solve(marginal, t(cross)))
}

test_that("collapsed discount odds and FFBS match the dense Gaussian posterior", {
  # Includes unequal precisions, mixed signs, a zero-information row and time zero.
  y <- matrix(c(2.2, -.1, 1.7, -.5, .2, 1.5, .6, .9), 4, 2)
  H <- array(c(.8, 0, -.3, 1.2, -1.1, 0, .4, .1), c(4, 2, 1))
  omega <- matrix(c(.8, 1.9, 2.2, 2, .5, .8, 2.3, .3), 4, 2)
  W <- cbind(c(.06, .02, .01, .12), c(.5, .24, .75, 1.1), c(1.2, 1.6, .8, 2.3))
  target <- lapply(seq_len(ncol(W)), function(j) dense_discount_gaussian(y, H, omega, W[, j]))
  log_likelihood <- vapply(target, `[[`, numeric(1), "log_likelihood")
  filter <- bdynets:::.gls_discount_filter(y, H, omega, W)
  expect_equal(diff(filter$log_likelihood), diff(log_likelihood), tolerance = 1e-10)

  set.seed(1906)
  j <- 2L
  n_draws <- 7000L
  draws <- replicate(n_draws, {
    b <- bdynets:::.gls_discount_ffbs(filter, W, j)
    c(attr(b, "initial"), as.numeric(b))
  })
  V <- target[[j]]$covariance
  sd_mean <- sqrt(diag(V) / n_draws)
  sd_cov <- sqrt((outer(diag(V), diag(V)) + V^2) / (n_draws - 1L))
  expect_lt(max(abs(rowMeans(draws) - target[[j]]$mean) / sd_mean), 5.5)
  expect_lt(max(abs(cov(t(draws)) - V) / sd_cov), 5.5)
})

test_that("one-bin collapsed update selects the discount from weighted marginal evidence", {
  cfg <- gls_control(discount_grid = c(.29, .93), discount_prior = c(.68, .32))
  Y <- matrix(c(1, 3), 1L)
  H <- array(c(1.2, -.8), c(1, 2, 1))
  offset <- matrix(c(.2, -.4), 1L)
  response <- matrix(c(1.8, -2.4), 1L)
  omega <- matrix(c(2.2, 1.9), 1L)
  paths <- lapply(cfg$discount_grid, function(d) bdynets:::reference_path(Y, H, offset, d, cfg))
  log_likelihood <- vapply(paths, function(ref) {
    dense_discount_gaussian(response, H, omega, ref$W)$log_likelihood
  }, numeric(1))
  log_weight <- log(cfg$discount_prior) + log_likelihood
  prob <- exp(log_weight - max(log_weight))
  prob <- prob / sum(prob)

  set.seed(611)
  samples <- replicate(2000, bdynets:::.gls_draw_discount_factor(Y, H, offset,
    response, omega, cfg, cfg$discount_grid[1], paths[[1]], TRUE)$discount)
  freq <- mean(samples == cfg$discount_grid[1])
  expect_lt(abs(freq - prob[1]), 5.5 * sqrt(prod(prob) / length(samples)))
  fixed <- bdynets:::.gls_draw_discount_factor(Y, H, offset, response, omega, cfg,
    cfg$discount_grid[2], paths[[2]], FALSE)
  expect_identical(fixed$ref, paths[[2]])
  expect_equal(fixed$discount, cfg$discount_grid[2])
  expect_equal(dim(fixed$beta), c(1L, 1L))
  expect_true(is.finite(attr(fixed$beta, "initial")))
})
