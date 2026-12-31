test_that("the AR field kernel handles fixed persistence, gaps and a stationary singleton", {
  set.seed(774)
  base <- list(y=matrix(c(4,0,7,3),2), fixed=matrix(log(3),2,2),
               h=c(.2,-.1), f=matrix(c(1,.4,-.3,.2),2),
               precision=solve(.3+.7*diag(2)), sigma=.2, omega=.4, volume=7,
               prior="adaptive", phi=-.42, phi_sd=.25, learn=FALSE,
               steps=c(1L,3L))
  before <- unserialize(serialize(base,NULL))
  x <- do.call(ar_effects,base)
  expect_identical(base,before)
  expect_identical(x$phi,base$phi)
  expect_true(all(is.finite(unlist(x))) && x$sigma>0 && x$omega>0 && x$omega<1)
  expect_false(identical(x$f,base$f))
  bad <- function(...)do.call(ar_effects,utils::modifyList(base,list(...)))
  expect_error(bad(steps=c(1L,0L)), "gap")
  expect_error(bad(phi=1), "Invalid")
  expect_error(bad(prior="unknown"), "Invalid")
  expect_error(bad(prior="graph"), "Invalid")
  expect_error(bad(learn=TRUE,phi_sd=0), "Invalid")
  z <- ar_effects(matrix(0),matrix(0),0,matrix(0),matrix(1),.3,0,3,
                  "graph",0,.2,TRUE,1L)
  expect_identical(z$omega,0)
  expect_true(is.finite(z$phi) && abs(z$phi)<1 && z$sigma>0)
})

test_that("the AR update preserves the independent priors and joint latent covariance", {
  # Negligible exposures remove the likelihood. Start every transition at
  # an independent stationary prior draw. Three observed times have gaps
  # of 1 and 2. Innovations reconstructed after each update must be iid in
  # time even for negative phi, and retain the graph correlation in space.
  set.seed(98887)
  reps <- 4000L
  M <- 14
  K <- .4+.6*diag(2)
  prec <- solve(K)
  s <- c(1L,1L,2L)
  y <- matrix(0,3,2)
  off <- y-500
  ps <- .48
  for (pr in c("default","adaptive","light","graph")) {
    learn <- pr!="graph"
    phi <- if(learn)tanh(rnorm(reps,0,ps)) else rep(-.72,reps)
    omega <- if(pr=="graph")rep(0,reps) else runif(reps)
    if(pr=="default"){
      sig <- abs(rnorm(reps,sd=log(2)/qnorm(.975)))
    } else {
      D <- if(pr=="light") (rnorm(reps)/qnorm(.975))^2 else {
        frac <- rbeta(reps,.5,3)
        frac/(1-frac)
      }
      sig <- sqrt(log1p(D/M))
    }
    A <- matrix(rnorm(9L*reps),reps)
    A[,7:9] <- K[1,2]*A[,4:6]+sqrt(1-K[1,2]^2)*A[,7:9]
    for(j in c(1L,4L,7L)){
      A[,j+1L] <- phi*A[,j]+sqrt(1-phi^2)*A[,j+1L]
      A[,j+2L] <- phi^2*A[,j+1L]+sqrt(1-phi^4)*A[,j+2L]
    }
    dr <- vapply(seq_len(reps),function(i){
      z <- ar_effects(y,off,A[i,1:3],matrix(A[i,4:9],3),prec,sig[i],omega[i],
                      M,pr,phi[i],ps,learn,s)
      c(z$phi,z$sigma,z$omega,z$h,z$f)
    },numeric(12L))
    if(learn){
      expect_lt(abs(mean(atanh(dr[1,]))),.05)
      expect_lt(abs(mean((atanh(dr[1,])/ps)^2)-1),.14)
      expect_lt(abs(mean(dr[3,])-.5),.03)
    } else {
      expect_equal(unname(dr[1,]),phi)
      expect_true(all(dr[3,]==0))
    }
    q <- M*expm1(dr[2,]^2)
    u <- switch(pr, default=2*pnorm(dr[2,]*qnorm(.975)/log(2))-1,
                light=2*pnorm(sqrt(q)*qnorm(.975))-1, pbeta(q/(1+q),.5,3))
    expect_lt(abs(mean(u)-.5),.03)
    E <- t(dr[4:12,])
    p <- dr[1,]
    for(j in c(1L,4L,7L)){
      E[,j+2L] <- (E[,j+2L]-p^2*E[,j+1L])/sqrt(1-p^4)
      E[,j+1L] <- (E[,j+1L]-p*E[,j])/sqrt(1-p^2)
    }
    S <- diag(3)
    S[2:3,2:3] <- K
    expect_lt(max(abs(cov(E)-kronecker(S,diag(3)))),.14)
    expect_lt(max(abs(colMeans(E))),.095)
  }
})
