test_that("GLS integrates the level and lag jointly after a full count row", {
  # Direct two-dimensional integration under independent initial Gaussian
  # innovations. Opposite signs on row 2 expose the covariance contribution.
  set.seed(117)
  off <- log(rbind(c(2,5,12), c(4,5,7)))
  Y <- rbind(c(6,9,8),c(1,0,1))
  H <- rbind(c(.8,-.22,.35), c(-1,0,1))
  Wa <- .08
  W <- c(.25,.12)
  m <- c(.12,-.16)
  noise <- c(.38,-.31)
  z <- seq(-9,9,by=.1)
  q <- expand.grid(a=z,b=z)
  x <- cbind(m[1]+sqrt(Wa)*q$a,m[2]+sqrt(W[1])*q$b)
  for(size in c(Inf,2.5)) {
    p <- dnorm(q$a)*dnorm(q$b)
    for(j in 1:3) {
      r <- exp(off[1,j]+x[,1]+H[1,j]*x[,2])
      p <- p * if(is.finite(size)) dnbinom(Y[1,j],size,mu=r) else dpois(Y[1,j],r)
    }
    p <- p/sum(p)
    post <- colSums(p*x)
    center <- sweep(x,2,post)
    R <- crossprod(center,p*center)+diag(c(Wa,W[2]))
    expect_gt(abs(R[1,2]),1e-4)
    ans <- .agls_filterMatchedLevel(off,Y,diag(3),0*Y,numeric(2),H,
             m[2],W,rep(noise[2],2),0,0,size,m[1],Wa,rep(noise[1],2))
    D <- cbind(1,H[2,])
    loc <- off[2,]+drop(D%*%post)
    variance <- diag(D%*%R%*%t(D))
    expect_equal(ans$location[2,],loc,tolerance=1e-8)
    expect_equal(ans$variance[2,],variance,tolerance=1e-8)
    expect_equal(ans$mean[2,],exp(loc+.5*variance),tolerance=1e-8)
    # Both simulated rates and integrated means use the same joint law.
    expect_equal(log(ans$rate[2,]),loc+drop(D%*%t(chol(R))%*%noise),tolerance=1e-8)
  }
})

test_that("RE filtering jointly updates the states and refreshes the network effect", {
  # Choose K so that the first two log rates are independent. Then exact
  # posterior state moments follow from two univariate tilted distributions.
  set.seed(47)
  off <- log(rbind(c(4,23),c(6,3)))
  H <- rbind(c(.5,-.37),c(-.2,.6))
  Y <- rbind(c(1,42),c(6,2))
  W <- c(.6,.12)
  Wa <- .04
  R <- diag(c(Wa,W[1]))
  m <- c(-.11,.19)
  s <- .45
  omega <- .1
  D <- cbind(1,H[1,])
  rho <- -(Wa+prod(H[1,])*W[1])/s^2
  K <- diag(2)
  K[1,2] <- K[2,1] <- (rho-omega)/(1-omega)
  V <- D%*%R%*%t(D)+s^2*(omega+(1-omega)*K)
  expect_lt(abs(V[1,2]),1e-12)
  G <- R%*%t(D)%*%diag(1/sqrt(diag(V)))
  e <- seq(-10,10,by=.02)
  for(size in c(Inf,1.8)) {
    tilted <- vapply(1:2,function(j) {
      rate <- exp(off[1,j]+sum(D[j,]*m)-s^2/2+sqrt(V[j,j])*e)
      wt <- dnorm(e)*if(is.finite(size)) dnbinom(Y[1,j],size,mu=rate) else dpois(Y[1,j],rate)
      wt <- wt/sum(wt)
      a <- sum(wt*e)
      c(a,sum(wt*(e-a)^2))
    },numeric(2))
    post <- m+drop(G%*%tilted[1,])
    R2 <- R+G%*%diag(tilted[2,]-1)%*%t(G)+diag(c(Wa,W[2]))
    D2 <- cbind(1,H[2,])
    ans <- .agls_filterMatchedLevel(off,Y,K,0*Y,c(.6,-.4),H,m[2],W,
             numeric(2),s,omega,size,m[1],Wa,numeric(2))
    expect_equal(ans$location[2,],off[2,]+drop(D2%*%post)-s^2/2,tolerance=1e-8)
    expect_equal(ans$variance[2,],diag(D2%*%R2%*%t(D2))+s^2,tolerance=1e-8)
    expect_equal(ans$mean,exp(ans$location+ans$variance/2),tolerance=1e-12)
    expect_equal(log(ans$rate),ans$location+c(.6,-.4)*s*sqrt(omega))
  }
})

test_that("the common level can adapt with zero lag loadings across narrow and wide panels", {
  # Extra sites have vanishing rates and carry negligible information.
  go <- function(k,sigma,size,add) {
    set.seed(2181)
    y <- matrix(0,4,k)
    y[,1:3] <- 2
    y[2,1:3] <- 2+add
    a <- matrix(-100,4,k)
    a[,1:3] <- log(2)
    .agls_filterMatchedLevel(a,y,diag(k),0*y,numeric(4),0*y,.3,rep(.1,4),
                             numeric(4),sigma,.23,size,0,.04,numeric(4))
  }
  for(sigma in c(0,.4)) for(size in c(Inf,3)){
    ref <- go(3,sigma,size,0)
    high <- go(3,sigma,size,12)
    for(nm in c("rate","draw","mean","location","variance"))
      expect_identical(high[[nm]][1:2,],ref[[nm]][1:2,])
    expect_true(all(high$mean[3,]>ref$mean[3,]))
    expect_equal(go(35,sigma,size,12)$mean[,1:3],high$mean,tolerance=1e-9)
  }
})

test_that("static draws are fixed offsets and dynamic draws start at their sampled level", {
  set.seed(334)
  Y <- matrix(rpois(72,4),24,dimnames=list(NULL,letters[1:3]))
  graph <- gls_graph(data.frame(name=letters[1:3]),diag(3)[,c(2,3,1)])
  for(m in c("GLS","RE-GLS")) {
    cfg <- gls_adaptive_control(n_iter=16,burn_mcmc=8,n_chains=1,seed=70,
         matched=m,expanded=TRUE,work_prior="adaptive",projected_scale=.3,level_discount=NULL)
    fit <- gls_fit_adaptive(Y,graph,matrix(sin(1:24),24),2:20,control=cfg,max_workers=1L)
    # Controlled fixture with a mixture of static and evolving draws.
    levels <- fit
    levels$control$level_discount <- c(1,.6)
    levels$control$level_scale <- .15
    levels$chains[[1]]$pars <- cbind(fit$chains[[1]]$pars,
        level_last=rep(c(0,.2,-.3,.1),2),level_discount=rep(c(1,1,.6,.6),2))
    fc <- function(x,ids) predict(x,draws=ids,seed=99,rate_moments=TRUE)
    expect_identical(fc(fit,1L),fc(levels,1L))
    static <- fit
    ix <- fit$layout$intercept
    static$chains[[1]]$b[2,ix] <- static$chains[[1]]$b[2,ix]+.2
    expect_equal(fc(static,2L),fc(levels,2L),tolerance=1e-10)
    old <- fc(fit,1:4)
    dyn <- fc(levels,1:4)
    inc <- c(0,.2,-.3,.1)
    W <- c(0,0,rep(.15^2*.4/.6,2))
    expect_equal(dyn$rate_moments$location[1,,]-old$rate_moments$location[1,,],
                 matrix(inc,3,4,byrow=TRUE),tolerance=1e-10)
    expect_equal(dyn$rate_moments$variance[1,,]-old$rate_moments$variance[1,,],
                 matrix(W,3,4,byrow=TRUE),tolerance=1e-10)
    # A shared alpha draw shifts all receivers by the same amount.
    shift <- log(dyn$lambda[1,,]/old$lambda[1,,])
    expect_equal(shift,matrix(shift[1,],3,4,byrow=TRUE),tolerance=1e-10)
    expect_gt(abs(shift[1,3]-inc[3]),1e-8)
  }
})

test_that("level forecasts keep draw pairing, skipped observations and worker streams", {
  set.seed(807)
  Y <- matrix(rpois(84,5),28,dimnames=list(NULL,letters[1:3]))
  g <- gls_graph(data.frame(name=letters[1:3]),matrix(1,3,3)-diag(3))
  Q <- matrix(cos(1:28),28)
  ids <- c(1L,5L,12L,16L,23L)
  for(m in c("GLS","RE-GLS")) for(family in c("poisson","nb")) {
    cfg <- gls_adaptive_control(n_iter=20,burn_mcmc=8,n_chains=2,seed=802,
        likelihood=family,matched=m,expanded=TRUE,work_prior="adaptive",
        projected_scale=.3,level_discount=.7,level_scale=.12)
    train <- function(path=NULL)
      gls_fit_adaptive(Y,g,Q,2:23,control=cfg,checkpoint_dir=path,
                       checkpoint_every=4L,max_workers=1L)
    mem <- train()
    disk <- train(tempfile("level-pred-"))
    fc <- function(z,rows=24:28,workers=1L,seed=177)
      predict(z,rows=rows,draws=ids,seed=seed,max_workers=workers,rate_moments=TRUE)
    a <- fc(mem)
    expect_identical(a,fc(disk,workers=2L))
    expect_identical(a$mean,fc(mem,seed=178)$mean)
    expect_equal(unname(a$mean),apply(exp(a$rate_moments$location+
                                       .5*a$rate_moments$variance),1:2,mean))
    pars <- do.call(rbind,lapply(mem$chains,function(x)x$pars))
    expect_true(all(pars[,"level_discount"]==.7))
    if(family=="nb")expect_equal(unname(a$nb_size),unname(pars[ids,"nb_size"]))
    b <- fc(disk,c(24L,26L))
    for(field in c("lambda","y"))
      expect_identical(b[[field]],a[[field]][c(1,3),,])
    expect_identical(b$mean,a$mean[c(1,3),])
    altered <- mem
    altered$Y[25,] <- altered$Y[25,]+20
    c0 <- fc(altered)
    expect_identical(c0$mean[1:2,],a$mean[1:2,])
    expect_gt(max(abs(a$mean[3,]-c0$mean[3,])),1e-6)
    # One more row uses the last observed counts, never its placeholder.
    last <- predict(mem,rows=29L,draws=ids,next_covariates=.2)
    expect_true(all(is.finite(last$mean) & last$mean>0))
  }
})
