test_that("projected innovation reference is independent of count scale", {
  expect_error(gls_adaptive_control(matched=NULL,projected_scale=.3),"matched Poisson")
  expect_equal(gls_adaptive_control(projected_scale=.3,matched="GLS",likelihood="nb")$projected_scale,.3)
  for(s in list(0,NA,NaN,Inf,-1,numeric(),c(.2,.3),TRUE))
    expect_error(gls_adaptive_control(matched="GLS",projected_scale=s),"finite scale")
  y <- matrix(1:12,4)
  h <- y/100
  a <- .agls_dynamics(.8,.25)
  rp <- .agls_ref_path(y,h,h,a)
  expect_identical(rp,.agls_ref_path(y*1000,h,h+6,a))
  expect_equal(rp$W,rep(.25,4))
  expect_equal(rp$penalty,-.5*sum((h/.25)^4))
  expect_equal(.agls_ref_path(y,-h,h,a),rp)
  expect_lt(.agls_ref_path(y,h*50,h,a)$penalty,-1000)
  expect_identical(.agls_ref_path(y,h,h,.92),.gls_reference(y,h,h,.92,c(0,1),FALSE))
})

test_that("joint innovation scaling accounts for all prior and volume terms", {
  set.seed(93)
  B <- rnorm(7); L <- rnorm(7)/8
  b <- rnorm(10); x <- matrix(rnorm(63),9)
  H <- x%*%L
  d <- .agls_dynamics(.91,.4)
  ref <- .agls_ref_path(H,H,H,d)
  s <- runif(7,.03,.4); ce <- .25
  a <- .agls_grid_transport(B,L,b,ref,s,ce,.05)
  r <- a$r
  r1 <- .agls_ref_path(H,H/r,H,list(W=.05,scale=.4))
  back <- .agls_grid_transport(B,L/r,b*r,r1,s,ce,d$W)
  expect_equal(a$log_ratio,-back$log_ratio)
  target <- function(l,b,rp) {
    sum(dnorm(diff(b),0,sqrt(rp$W),log=TRUE))+dnorm(b[1],log=TRUE)+
      .agls_pair_density(.5*((B/s)^2+(l/(s*ce))^2))+rp$penalty
  }
  expect_equal(a$log_ratio,target(L/r,b*r,r1)-target(L,b,ref)+(length(b)-length(L))*log(r))
})

test_that("both projected Poisson models restart and forecast with the selected variance", {
  set.seed(14)
  Y <- matrix(rpois(48,3),16,dimnames=list(NULL,letters[1:3]))
  gr <- gls_graph(data.frame(name=letters[1:3]),diag(3)[,c(2,3,1)])
  q <- matrix(sin(1:16),16)
  for(m in c("GLS","RE-GLS")){
    cfg <- gls_adaptive_control(n_iter=24L,burn_mcmc=12L,n_chains=1L,
           matched=m,expanded=TRUE,work_prior="adaptive",projected_scale=.3,level_discount=NULL)
    go <- function(path=NULL,resume=FALSE,control=cfg)
      gls_fit_adaptive(Y,gr,q,2:14,control=control,checkpoint_dir=path,
        checkpoint_every=6L,max_workers=1L,resume=resume)
    mem <- go()
    path <- tempfile()
    disk <- go(path)
    restored <- go(path,TRUE)
    expect_identical(gls_load_draws(restored)$chains[[1]]$pars,mem$chains[[1]]$pars)
    p <- predict(mem,rows=15:16,draws=1:12)
    expect_identical(p,predict(restored,rows=15:16,draws=1:12))
    pp <- predict(restored,rows=15:16,draws=1:12,rate_moments=TRUE)
    rm <- pp$rate_moments
    u <- exp(rm$location+rm$variance/2)
    expect_equal(unname(pp$mean),apply(u,1:2,mean))
    expect_equal(unname(rm$max_share),apply(u,1:2,max)/apply(u,1:2,sum))
    expect_equal(unname(rm$chain_mean[,,1]),unname(p$mean))
    expect_identical(pp$lambda,p$lambda)
    expect_identical(pp$y,p$y)
    expect_error(predict(mem,rate_moments=NA),"rate_moments")
    expect_error(go(path,TRUE,within(cfg,projected_scale<-.2)))
    h <- mem$chains[[1]]
    l <- mem$layout
    pr <- predict(mem,rows=15L,draws=1L)
    X <- mem$lags$X[15,,drop=FALSE]
    H <- .agls_product(X,h$ell[1,],l)
    off <- .agls_product(X,h$b[1,l$terms],l)+h$b[1,l$intercept]+q[15,1]*h$calendar[1,]
    delta <- h$pars[1,"discount"]
    expect_equal(c(pr$mean),c(exp(off+H*tail(h$beta[1,],1)+.5*H^2*(1-delta)/delta)))
    expect_true(all(is.finite(p$lambda)))
  }
})
