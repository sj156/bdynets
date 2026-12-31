test_that("AR refresh preserves rates and matches dense marginal grid odds", {
  set.seed(6236)
  for (n in c(1L,6L)) for (omega in c(0,.5)) {
    k <- 3L
    K <- cov2cor(crossprod(matrix(rnorm(k*k),k))+diag(k))
    P <- solve(K)
    H <- matrix(rnorm(n*k),n)
    f <- matrix(rnorm(n*k),n)
    h <- rnorm(n)
    beta <- cumsum(rnorm(n+1L))
    sigma <- .26
    Ws <- matrix(exp(rnorm(n*4L)-1),n)
    tilt <- rnorm(ncol(Ws))
    steps <- rep(c(1L,2L,1L,7L),length.out=n)
    gap <- abs(outer(cumsum(steps),cumsum(steps),"-"))
    eta <- function(beta,h,f) H*beta[-1L]+sigma*(sqrt(omega)*h+sqrt(1-omega)*f)
    E <- eta(beta,h,f)
    D <- diag(c(t(H))) %*% kronecker(diag(n),matrix(1,k,1L))
    seen <- c(t(E))
    for (phi in c(0,-.62,.89)) {
      draw <- function(beta,h,f)
        .agls_ar_refresh(H,beta,h,f,sigma,omega,P,Ws,tilt,phi,steps)
      z <- draw(beta,h,f)
      expect_equal(eta(z$beta,z$h,z$f),E,tolerance=1e-10)
      expect_true(z$index %in% seq_len(ncol(Ws)))
      # Direct Gaussian marginalization over both persistent fields
      # and beta in the full receiver-by-time observation space.
      A <- kronecker(phi^gap,sigma^2*(omega+(1-omega)*K))
      lw <- tilt+apply(Ws,2L,function(W) {
        times <- 1+cumsum(W)
        V <- A+D%*%outer(times,times,pmin)%*%t(D)
        -.5*(sum(seen*solve(V,seen))+as.numeric(determinant(V)$modulus))
      })
      expect_equal(diff(z$log_weights),diff(lw),tolerance=1e-9)
      z2 <- draw(z$beta,z$h,z$f)
      expect_equal(diff(z$log_weights),diff(z2$log_weights),tolerance=1e-9)
      if (phi==0) {
        old <- .agls_collapsed_refresh(H,beta,h,f,sigma,omega,P,Ws,tilt)
        expect_equal(z$log_weights,old$log_weights,tolerance=1e-9)
      }
    }
  }
})

test_that("AR path draw matches dense Gaussian conditionals and orthogonal completion", {
  set.seed(2715)
  n <- 5L
  k <- 2L
  K <- .3+.7*diag(k)
  P <- solve(K)
  H <- matrix(rnorm(n*k),n)
  f <- matrix(rnorm(n*k),n)
  h <- rnorm(n)
  beta <- rnorm(n+1L)
  W <- exp(rnorm(n)-2)
  phi <- -.39
  steps <- c(1L,2L,3L,1L,1L)
  sigma <- .35
  omega <- .6
  a <- sigma*sqrt(omega)
  b <- sigma*sqrt(1-omega)
  tm <- cumsum(steps)
  T0 <- phi^abs(outer(tm,tm,"-"))
  V <- kronecker(T0,a^2+b^2*K)
  E <- H*beta[-1L]+a*h+b*f
  D <- diag(c(t(H)))%*%kronecker(diag(n),matrix(1,k,1L))
  times <- 1+cumsum(W)
  Q <- solve(outer(times,times,pmin))+crossprod(D,solve(V,D))
  path_mean <- c(solve(Q,crossprod(D,solve(V,c(t(E))))))
  set.seed(412)
  z <- .agls_ar_refresh(H,beta,h,f,sigma,omega,P,matrix(W,n),NULL,phi,steps)
  expect_identical(z$index,1L)
  set.seed(412)
  path <- path_mean + backsolve(chol(Q),rev(rnorm(n)))
  initial <- path[1L]/(1+W[1L])+sqrt(W[1L]/(1+W[1L]))*rnorm(1)
  expect_equal(z$beta,c(initial,path),tolerance=1e-10)
  # Given E and the new path, the remaining scalar field inherits
  # the time correlation exactly, with a reduced marginal variance.
  s <- sum(P)
  v <- a^2+b^2/s
  u <- c((E-H*path)%*%colSums(P))/s
  hdraw <- a*u/v + b/sqrt(s*v)*c(t(chol(T0))%*%rnorm(n))
  expect_equal(z$h,hdraw,tolerance=1e-10)
  expect_equal(z$f,(E-H*path-a*hdraw)/b,tolerance=1e-10)
})

test_that("AR refresh remains stable at small scales and checks inputs", {
  set.seed(411)
  H <- matrix(rep(c(1,2,3),2),3L)
  P <- solve(.2+.8*diag(2))
  h <- rnorm(3)
  f <- matrix(rnorm(6),3L)
  beta <- c(4,1,.9,.6)
  Ws <- cbind(c(.1,.2,.3),c(.2,.5,.8))
  draw <- function(phi,steps=rep(1L,3L))
    .agls_ar_refresh(H,beta,h,f,1e-12,1-1e-12,P,Ws,NULL,phi,steps)
  z <- draw(.8)
  lw <- apply(Ws,2L,function(w){
    w[1L] <- w[1L]+1
    sum(dnorm(c(beta[2L],diff(beta[-1L])),sd=sqrt(w),log=TRUE))
  })
  expect_equal(diff(z$log_weights),diff(lw),tolerance=1e-8)
  expect_error(draw(-1),"Invalid")
  expect_error(draw(.5,c(1L,0L,1L)),"Invalid")
})
