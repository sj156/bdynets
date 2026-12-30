# Numerical Jacobian of a proposal in its original (unscaled) coordinates.
transport_log_det <- function(fun, x) {
  J <- vapply(seq_along(x), function(i) {
    h <- diag(length(x))[, i] * 1e-6
    (fun(x+h) - fun(x-h)) / 2e-6
  }, numeric(length(x)))
  as.numeric(determinant(J, logarithm = TRUE)$modulus)
}

test_that("intercept and lag transports preserve the target, including their Jacobians", {
  set.seed(481)
  y <- matrix(rpois(27, 2), 9, 3)
  y[, 1] <- 0
  x <- function() matrix(rnorm(length(y)), nrow(y))
  X <- x(); history <- x()/4; field <- x()/5
  beta <- rnorm(10, sd = .2)
  ref <- function(H, off) .agls_ref_path(y, H, off, .95)
  likelihood <- function(H, off) {
    sum(dpois(y, exp(off+field+H*beta[-1]), log = TRUE)) +
      sum(dnorm(diff(beta), 0, sqrt(ref(H, off)$W), log = TRUE))
  }
  check <- function(jump, density, z, pack) {
    move <- jump(z, 1)
    rev <- jump(pack(move), -1)
    expect_equal(pack(rev), z, tolerance = 1e-9)
    expect_equal(move$log_ratio, -rev$log_ratio, tolerance = 1e-9)
    J <- transport_log_det(function(v) pack(jump(v, 1)), z)
    expect_equal(move$log_ratio, density(pack(move))-density(z)+J, tolerance = 1e-7)
  }
  H <- x()/10
  pool <- .agls_initial_pool(y, 2)
  offset <- function(z) sweep(history*z[5], 2, z[1:3], "+")
  jump <- function(z, sign) {
    pool$log_global <- log(z[4])
    off <- offset(z)
    .agls_int_jump(y, field, off, H, beta, ref(H, off), .95, pool, z[1:3],
                   history, z[5], .04*sign, -.15*sign)
  }
  density <- function(z) likelihood(H, offset(z)) +
    sum(dnorm(z[1:3], pool$mean, z[4], log = TRUE)) +
    dnorm(z[4], 0, .agls_alpha_sd, log = TRUE) + dnorm(z[5], log = TRUE)
  check(jump, density, c(.1,.2,.4,.18,.6), function(v) c(v$alpha, exp(v$pool$log_global), v$slope))

  d <- .agls_dictionary(3, NULL, data.frame(target=1:3, source=c(1L,3L,2L)))
  layout <- .agls_layout(d, 3L)
  own <- d$target == d$source
  g <- c(0,-1,1)
  val <- function(b) .agls_product(X, b, layout)
  jump <- function(z, sign) {
    off <- val(z[1:3]); H <- val(z[4:6])
    .agls_lag_jump(X, layout, y, field, z[1:3], z[4:6], off, H, z[7:8], z[9:11],
                   z[12], g, own, 1.7, .25, beta, ref(H, off), .95,
                   sign*c(.25,-.18), sign*.12)
  }
  density <- function(z) {
    s <- z[7:8][1L+own]*exp(g*z[12])*z[9:11]
    likelihood(val(z[4:6]), val(z[1:3])) +
      sum(dnorm(z[1:6], 0, c(s,.25*s), log = TRUE)) +
      sum(dcauchy(z[7:11], log = TRUE)) - 1.7*z[12]
  }
  check(jump, density, c(rnorm(6,sd=.02),.12,.25,.11,1,4,.18),
        function(v) c(v$B,v$L,v$tau,v$lambda,v$chi))
})

test_that("complementary RE increments have the exact Gaussian mean and covariance", {
  set.seed(842)
  D <- matrix(rnorm(40),10,4)
  b <- .23
  s <- c(.1,.9,.03,1e-6)
  c0 <- s*rnorm(4)
  field <- matrix(rnorm(30),10)
  q <- c(-.2,1.4,-.1)
  anchor <- c(D %*% c0)+b*field[,2]
  J <- q[2]*crossprod(D)/b^2 + diag(s^-2)
  m <- solve(J, crossprod(D, q[2]*anchor/b+field[,-2]%*%q[-2])/b)
  # Replay standard normal inputs through an independently formed precision.
  set.seed(431)
  draw <- c0 + .agls_re_increment(D, c0, s, b, field%*%q, q[2])
  set.seed(431)
  expect_equal(c(chol(J)%*%(draw-m)), rnorm(4), tolerance=1e-8)
})

test_that("RE updates in independent color sets preserve the log intensity", {
  set.seed(152)
  k <- 32L
  P <- diag(k)*2
  P[abs(row(P)-col(P))==1L] <- -.4
  colors <- .agls_re_blocks(P)
  expect_equal(sort(as.integer(unlist(colors$groups))),seq_len(k))
  for (ix in colors$groups) {
    A <- P[ix,ix,drop=FALSE]
    expect_true(all(A[upper.tri(A)] == 0))
  }
  y <- matrix(rpois(8*k,1),8)
  Q <- matrix(seq(-1,1,length.out=8))
  X <- matrix(rnorm(8*k),8)
  dic <- .agls_dictionary(k,NULL,data.frame(target=1:k,source=1:k))
  layout <- .agls_layout(dic,k)
  beta <- seq(.70,.78,by=.01)
  D <- .agls_packed_design(X, layout$cols, Q, .25*beta[-1L], TRUE)
  pool <- list(mean=0, log_global=log(.1), calendar_mean=0, calendar_variance=.1)
  f <- matrix(rnorm(8*k),8)
  zero <- 0*y; v <- numeric(k)
  ref <- .agls_ref_path(y,zero,zero,.95)
  z <- .agls_re_regression(y,X,Q,layout,D,pool,rep(.08,k),.25,v,matrix(v,1),v,v,
                           zero,zero,zero,beta,f,.25,P,colors,ref,.95)
  expect_gt(z$acc,0)
  expect_equal(z$calendar,Q%*%z$gamma)
  expect_equal(z$off,sweep(.agls_product(X,z$B,layout),2,z$alpha,"+")+z$calendar)
  expect_equal(z$H,.agls_product(X,z$L,layout))
  expect_equal(z$off+z$H*beta[-1]+.25*z$f,.25*f)
})
