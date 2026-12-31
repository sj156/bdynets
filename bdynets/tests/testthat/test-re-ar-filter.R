test_that("AR network forecasts respect the terminal state, elapsed steps and joint covariance", {
  ar <- get(".agls_filterMatchedAR",asNamespace("bdynets"))
  K <- matrix(c(1,.4,.4,1),2)
  H <- matrix(c(.3,-.4),1)
  off <- log(matrix(c(2,5),1))
  u <- c(.42,-.15)
  phi <- -.45
  sigma <- .3
  omega <- .65
  beta <- .17
  W <- .2
  set.seed(481)
  for(gap in c(1L,2L,17L)){
    rho <- phi^gap
    cov <- W*crossprod(H)+(1-rho^2)*sigma^2*(omega+(1-omega)*K)
    loc <- off+H*beta+rho*u-.5*sigma^2
    run <- function(z) ar(off,off*0,K,matrix(z,1),H,beta,W,0,sigma,omega,3,phi,u,gap)
    base <- run(c(0,0))
    expect_equal(base$location,loc)
    expect_equal(base$variance,matrix(diag(cov),1))
    expect_equal(base$mean,exp(loc+.5*base$variance))
    basis <- vapply(1:2,function(i)c(log(run(diag(2)[,i])$rate)-loc),numeric(2))
    expect_equal(tcrossprod(basis),cov,tolerance=1e-11)
  }
})

test_that("AR network EP carries beta-effect cross-covariance under both count laws", {
  ar <- get(".agls_filterMatchedAR",asNamespace("bdynets"))
  a <- log(c(5,7))
  h <- c(.5,-.42)
  W <- c(.3,.15)
  phi <- .72
  u <- .2
  b <- -.36
  sigma <- .55
  y <- c(16,7)
  gaps <- c(2L,1L)
  r <- phi^gaps
  set.seed(129)
  for(size in c(3,Inf)) {
    obj <- ar(matrix(a),matrix(y),matrix(1),matrix(0,2,1),matrix(h),b,W,c(0,0),
              sigma,.25,size,phi,u,gaps)
    # Independent univariate quadrature on the first log rate, followed by
    # exact Gaussian conditioning for the second log rate given the first.
    m <- a+h*b+c(r[1],prod(r))*u-.5*sigma^2
    v <- h^2*cumsum(W)+sigma^2*(1-cumprod(r)^2)
    cross <- prod(h)*W[1]+r[2]*sigma^2*(1-r[1]^2)
    z <- seq(-12,12,length.out=24001L)
    mu <- exp(m[1]+sqrt(v[1])*z)
    wt <- dnorm(z)*if(is.finite(size)) dnbinom(y[1],mu=mu,size=size) else dpois(y[1],mu)
    wt <- wt/sum(wt)
    delta <- sum(wt*z)
    postvar <- sum(wt*(z-delta)^2)
    expect_equal(obj$location[2,1],m[2]+cross/sqrt(v[1])*delta,tolerance=1e-8)
    expect_equal(obj$variance[2,1],v[2]+cross^2/v[1]*(postvar-1),tolerance=1e-8)
    expect_equal(obj$prior_m[2],b+W[1]*h[1]/sqrt(v[1])*delta,tolerance=1e-8)
    expect_equal(obj$prior_v[2],sum(W)+(W[1]*h[1])^2/v[1]*(postvar-1),tolerance=1e-8)
  }
})

test_that("AR network filtering is causal and reduces to the independent model at zero", {
  ar <- get(".agls_filterMatchedAR",asNamespace("bdynets"))
  iid <- get(".agls_filterMatched",asNamespace("bdynets"))
  Y <- cbind(1:6,4:9)
  K <- matrix(c(1,.3,.3,1),2)
  H <- cbind(sin(1:6)*.2,cos(1:6)*.4)
  off <- log(Y+1)
  W <- rep(.18,6)
  noise <- Y*0
  z <- numeric(6)
  steps <- c(1L,1L,1L,17L,1L,1L)
  run <- function(phi,size,sig=.28,observed=Y,h=H,gaps=steps) {
    set.seed(33)
    ar(off,observed,K,noise,h,.1,W,z,sig,.4,size,phi,c(0,0),gaps)
  }
  for(size in c(4,Inf)){
    for(sig in c(0,.28)){
      a <- run(0,size,sig)
      b <- iid(off,Y,K,noise,z,H,.1,W,z,sig,.4,size)
      for(nm in c("mean","rate","prior_m","prior_v"))
        expect_equal(a[[nm]],b[[nm]],tolerance=1e-9)
    }
    original <- run(.6,size)
    changed <- Y
    changed[3:6,] <- changed[3:6,]+8
    alter <- run(.6,size,observed=changed)
    for(nm in c("mean","rate","draw","location","variance"))
      expect_identical(original[[nm]][1:3,],alter[[nm]][1:3,])
    expect_gt(max(abs(original$mean[4:6,]-alter$mean[4:6,])),1e-4)
    # Information reaches subsequent rows even without a dynamic loading.
    pure <- run(.7,size,h=0*H)
    expect_gt(max(abs(pure$mean[2,]-exp(off[2,]))),1e-3)
  }
  expect_error(run(1,3))
  expect_error(run(.5,3,gaps=steps*0L))
})
