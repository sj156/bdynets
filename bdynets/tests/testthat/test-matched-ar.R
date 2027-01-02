test_that("AR controls are opt-in, stationary and calibrated",{
  base <- gls_adaptive_control(matched="RE-GLS")
  expect_identical(base,gls_adaptive_control(matched="RE-GLS",re_ar=0))
  q <- gls_adaptive_control(matched="RE-GLS",re_ar="learn")
  expect_equal(2*pnorm(atanh(.5)/q$re_phi_sd)-1,.95)
  for (bad in list(-1,1,Inf,NA_real_,TRUE,"bad",numeric(0),c(.3,.5)))
    expect_error(gls_adaptive_control(matched="RE-GLS",re_ar=bad),"re_ar")
  expect_error(gls_adaptive_control(matched="GLS",re_ar="learn"),"re_ar")
  expect_error(gls_adaptive_control(matched=NULL,re_ar=.2),"re_ar")
  expect_error(gls_adaptive_control(matched="RE-GLS",re_ar="learn",re_phi_sd=0),"re_phi_sd")
})

test_that("temporal solves and regression updates use the stationary precision",{
  set.seed(1382)
  gaps <- c(1L,1L,4L,17L,1L,2L,3L,1L)
  x <- matrix(rnorm(24),8,3)
  for(r in c(.47,-.7,0)){
    a <- .agls_ar_time(r,gaps)
    Q <- solve(r^abs(outer(cumsum(gaps),cumsum(gaps),"-")))
    expect_equal(.agls_ar_prec(x,a),Q%*%x)
    expect_equal(.agls_ar_prec(x[,1L],a),drop(Q%*%x[,1L]))
    expect_equal(crossprod(.agls_ar_whiten(x,a)),crossprod(x,Q%*%x))
    M <- cbind(1,x[,1])
    s0 <- c(.2,.4)
    b <- c(1,0); mu <- c(.5,.1)
    p <- diag(1/s0^2)
    J <- p+crossprod(M,Q%*%M)
    g <- p%*%(b-mu)-crossprod(M,Q%*%x[,2])
    set.seed(527); direct <- solve(J,g)+backsolve(chol(J),rnorm(2))
    set.seed(527); fit <- .agls_move_center(x[,2],b,mu,s0,M,a$r,a$sd)
    expect_equal(fit$center,b-drop(direct))
    expect_equal(fit$level,x[,2]+drop(M%*%direct))
  }
})

test_that("matched persistent RE-GLS supports prediction, either family, and exact resume",{
  set.seed(751)
  Y <- matrix(rpois(108,8),36)
  graph <- gls_graph(data.frame(name=letters[1:3]),matrix(1,3,3)-diag(3))
  Q <- matrix(sin(1:36),36)
  gaps <- rep(1L,36L);gaps[c(9L,31L)] <- 17L
  for (form in c("poisson","nb")){
    cfg <- gls_adaptive_control(n_iter=30,burn_mcmc=10,n_chains=2,seed=601,
          expanded=TRUE,matched="RE-GLS",re_ar="learn",likelihood=form,
          work_prior="adaptive",projected_scale=.4,innovation_reference=.95,dynamic_shrinkage=TRUE)
    run <- function(dir=NULL,resume=FALSE,gap=gaps,control=cfg)
      gls_fit_adaptive(Y,graph,Q,2:30,control=control,max_workers=1L,re_steps=gap,
                       checkpoint_dir=dir,checkpoint_every=5L,resume=resume)
    for(bad in list(gaps[-1L],gaps-.5,gaps*0,NA_real_))expect_error(run(gap=bad),"re_steps")
    mem <- run()
    expect_true("re_phi"%in%gls_diagnostics(mem)$parameter)
    expect_true(all(abs(mem$chains[[1]]$pars[,"re_phi"])<1))
    expect_identical(dim(mem$chains[[1]]$last),c(20L,3L))
    dir <- tempfile()
    disk <- run(dir)
    resume <- run(dir,TRUE)
    expect_error(run(dir,TRUE,replace(gaps,9L,1L)))
    expect_error(run(dir,TRUE,control=utils::modifyList(cfg,list(re_phi_sd=.12))))
    ids <- c(3L,10L,22L,35L)
    a <- predict(mem,rows=31:36,seed=208,draws=ids,rate_moments=TRUE)
    b <- predict(disk,rows=31:36,seed=208,draws=ids,rate_moments=TRUE)
    c0 <- predict(resume,rows=31:36,seed=208,draws=ids,rate_moments=TRUE)
    expect_identical(a,b)
    expect_identical(b,c0)
    expect_equal(a$y[c(1,4),,],predict(disk,rows=c(31L,34L),seed=208,draws=ids)$y)
    expect_equal(unname(a$mean),apply(exp(a$rate_moments$location+a$rate_moments$variance/2),1:2,mean))
    expect_identical(gls_load_draws(disk)$chains[[2L]]$last,mem$chains[[2L]]$last)
    expect_equal(a$mean,predict(mem,rows=31:36,seed=129,draws=ids)$mean)
    # Distinct terminal u changes the first forecast by exactly r times its shift on log scale.
    mod <- mem
    for(i in 1:2)mod$chains[[i]]$last <- mod$chains[[i]]$last+1
    mod$re_steps[31L] <- mem$re_steps[31L] <- 1L
    m1 <- predict(mem,rows=31L,draws=3L)$mean
    m2 <- predict(mod,rows=31L,draws=3L)$mean
    expect_equal(as.numeric(log(m2/m1)),rep(unname(mem$chains[[1L]]$pars[3L,"re_phi"]),3))
  }
})

test_that("a fixed signed AR parameter works with the reference filter and default priors",{
  set.seed(781)
  Y <- matrix(rpois(60,3),20,3)
  g <- gls_graph(data.frame(name=letters[1:3]),matrix(1,3,3)-diag(3))
  cfg <- gls_adaptive_control(matched="RE-GLS",re_ar=-.3,n_iter=20L,burn_mcmc=10L,n_chains=1L)
  a <- gls_fit_adaptive(Y,g,train_rows=2:16,control=cfg)
  expect_equal(unname(a$chains[[1]]$pars[,"re_phi"]),rep(-.3,10))
  expect_false("re_phi"%in%gls_diagnostics(a)$parameter)
  expect_true(all(is.finite(predict(a,rows=17:20)$mean)))
})
