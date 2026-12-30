test_that("collapsed RE grid probabilities match the dense marginal Gaussian", {
  set.seed(9075)
  for (n in c(1L, 6L)) for (omega in c(0, .4)) {
    k <- 3L
    sigma <- .37
    K <- cov2cor(crossprod(matrix(rnorm(k*k), k))+diag(k))
    P <- solve(K)
    H <- matrix(rnorm(n*k), n)
    beta <- cumsum(rnorm(n+1L))
    f <- matrix(rnorm(n*k), n)
    h <- rnorm(n)
    Ws <- matrix(exp(rnorm(n*4L)-2),n)
    eta <- function(beta,h,f) H*beta[-1L]+sigma*(sqrt(omega)*h+sqrt(1-omega)*f)
    E <- eta(beta,h,f)
    z <- .agls_collapsed_refresh(H,beta,h,f,sigma,omega,P,Ws)
    expect_equal(eta(z$beta,z$h,z$f), E, tolerance=1e-10)
    expect_true(z$index %in% seq_len(ncol(Ws)))
    # Dense independent check in the full n*k-dimensional observation space.
    noise <- kronecker(diag(n), sigma^2*(omega+(1-omega)*K))
    D <- diag(c(t(H))) %*% kronecker(diag(n),matrix(1,k,1L))
    seen <- c(t(E))
    lw <- apply(Ws, 2L, function(W) {
      times <- 1+cumsum(W)
      A <- noise + D %*% outer(times,times,pmin) %*% t(D)
      -.5*(sum(seen*solve(A,seen))+as.numeric(determinant(A)$modulus))
    })
    expect_equal(diff(z$log_weights), diff(lw), tolerance=1e-9)
    # Reallocating the same linear predictor leaves all odds unchanged.
    z2 <- .agls_collapsed_refresh(H,z$beta,z$h,z$f,sigma,omega,P,Ws)
    expect_equal(diff(z$log_weights), diff(z2$log_weights), tolerance=1e-9)
  }
})

test_that("collapsed RE refresh handles constant loadings and vanishing noise", {
  set.seed(628)
  H <- matrix(rep(c(1,2,3),2),3L,2L)
  P <- solve(.2+.8*diag(2))
  h <- rnorm(3)
  f <- matrix(rnorm(6),3L)
  beta <- c(4,1,.9,.6)
  Ws <- cbind(c(.1,.2,.3),c(.2,.5,.8))
  omega <- 1-1e-12
  sigma <- 1e-12
  z <- .agls_collapsed_refresh(H,beta,h,f,sigma,omega,P,Ws)
  # In this limit the observed path is essentially exact. The latent
  # initial level integrates out, so the first marginal variance is 1+W1.
  lw <- apply(Ws,2L,function(w) {
    w[1L] <- w[1L]+1
    sum(dnorm(c(beta[2L],diff(beta[-1L])),sd=sqrt(w),log=TRUE))
  })
  expect_equal(diff(z$log_weights),diff(lw),tolerance=1e-8)
  eta <- function(beta,h,f) H*beta[-1L]+sigma*(sqrt(omega)*h+sqrt(1-omega)*f)
  expect_equal(eta(z$beta,z$h,z$f),eta(beta,h,f),tolerance=1e-11)
  flat <- .agls_collapsed_refresh(H*0,beta,h,f,.2,.5,P,Ws)
  expect_equal(diff(flat$log_weights),0,tolerance=1e-11)
  single <- .agls_collapsed_refresh(H,beta,h,f,.2,.5,P,Ws[,1L,drop=FALSE])
  expect_identical(single$index,1L)
  expect_error(.agls_collapsed_refresh(H,beta,h,f,.2,.5,P,Ws*0),"Invalid")
})
