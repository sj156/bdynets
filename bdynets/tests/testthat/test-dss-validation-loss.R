test_that("DSS evaluates marginal mixtures before averaging across links", {
  y <- matrix(c(0, 5, 1, 3), 2)
  lambda <- array(c(1, 3, 2, 4, .1, 9, 4, 1), c(2, 2, 2))
  probability <- (dpois(y, lambda[,,1]) + dpois(y, lambda[,,2])) / 2
  expect_equal(gls_dss_validation_loss(y, lambda), -rowMeans(log(probability)))
  mu <- (lambda[,,1] + lambda[,,2]) / 2
  expect_equal(gls_dss_validation_loss(y, lambda, "poisson_deviance"),
               rowMeans(poisson_deviance(y, mu)))
  expect_equal(gls_dss_validation_loss(matrix(1000), array(1, c(1,1,2))),
               -dpois(1000, 1, log = TRUE))
})

test_that("paired selection chooses the sparsest eligible candidate", {
  loss <- cbind(c(1,1,1,1), c(.8,.8,1.3,1.3), rep(2,4))
  found <- gls_dss_one_se(loss, c(4,2,1), block = 2)
  expect_equal(found$pick, 2L)
  expect_equal(found$eligible, c(TRUE,TRUE,FALSE))
})
