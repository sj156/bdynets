test_that("the RE path draw preserves the realized predictor", {
  set.seed(85916)
  n <- 12L
  H <- matrix(rnorm(3*n), n, 3)
  Q <- solve(cov2cor(solve(diag(3) + .3)))
  x <- list(beta=rnorm(n+1L), h=rnorm(n), f=matrix(rnorm(3*n),n,3))
  for (w in c(0, .35, .999999)) for (s in c(.2,1e-7)) {
    eta <- function(u) H*u$beta[-1L]+s*(sqrt(w)*u$h+sqrt(1-w)*u$f)
    z <- .agls_path_refresh(H, x$beta, x$h, x$f, s, w, Q, rep(.05,n))
    expect_equal(eta(z), eta(x), tolerance=1e-10)
    expect_true(all(is.finite(unlist(z))))
    expect_false(identical(z$beta, x$beta))
  }
})

test_that("the training start tolerates a very small loading SD", {
  set.seed(872)
  y <- matrix(rpois(60, 6), 20, 3)
  X <- scale(matrix(rnorm(60),20,3))
  Q <- matrix(rep(c(-1,1),10))
  layout <- list(m=3L,by_target=as.list(1:3),predictor=1:3)
  s <- .agls_training_start(y,X,Q,NULL,layout,1e-9,c(.9,.96),FALSE,1L)
  expect_true(any(is.finite(s$scores)))
  expect_true(all(is.finite(s$beta)))
})
