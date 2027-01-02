test_that("both discount grids are learned by default and opt-outs survive validation", {
  cfg <- gls_adaptive_control()
  expect_identical(cfg$matched,"RE-GLS")
  expect_identical(cfg$likelihood,"poisson")
  d <- (80:99)/100
  lag <- (90:99)/100
  wl0 <- dbeta(lag,19,1)
  w <- dbeta(d,19,1)
  w <- w/sum(w)
  expect_identical(cfg$level_discount,d)
  expect_identical(cfg$discount_grid,lag)
  expect_equal(cfg$level_prior,w)
  expect_equal(cfg$discount_prior,wl0/sum(wl0))
  expect_equal(sum(d*cfg$level_prior),.9478089,tolerance=1e-7)
  expect_equal(sum(lag*cfg$discount_prior),.9597524,tolerance=1e-7)
  expect_identical(gls_adaptive_control(lag_lower=.90,level_lower=.80),cfg)
  expect_identical(gls_adaptive_control(lag_lower=.80)$discount_grid,d)
  wide <- (40:99)/100
  wl <- gls_adaptive_control(lag_lower=.40)
  wh <- gls_adaptive_control(level_lower=.40)
  expect_equal(wl$discount_grid,wide)
  expect_equal(wl$level_discount,d)
  expect_equal(wh$level_discount,wide)
  expect_equal(wh$discount_grid,lag)
  expect_equal(wh$level_prior,wide^18/sum(wide^18))
  expect_equal(gls_adaptive_control(level_discount=seq(.8,.99,.01))$level_prior,w)
  expect_identical(do.call(gls_adaptive_control,wh),wh)
  expect_identical(gls_adaptive_control(level_discount=NULL,lag_lower=.8)$discount_grid,d)
  for (bad in list(0, .805, 1, NA, Inf, TRUE, c(.4,.8))) {
    expect_error(gls_adaptive_control(lag_lower=bad),"lower endpoint")
    expect_error(gls_adaptive_control(level_lower=bad),"lower endpoint")
  }
  expect_error(gls_adaptive_control(level_initial_sd=0),"level_initial_sd")
  expect_error(gls_adaptive_control(common_loading_penalty=-1),"common_loading_penalty")
  expect_error(gls_adaptive_control(level_discount=NULL,common_loading_penalty=1),"projected_scale")
  reverse <- gls_adaptive_control(discount_grid=rev(cfg$discount_grid),
                                  level_discount=rev(cfg$level_discount))
  expect_equal(reverse$discount_prior,rev(cfg$discount_prior))
  expect_equal(reverse$level_prior,rev(cfg$level_prior))
  uniform <- gls_adaptive_control(discount_grid=c(.6,.8),level_discount=c(.2,.4,.6))
  expect_equal(uniform$discount_prior,c(.5,.5))
  expect_equal(uniform$level_prior,rep(1/3,3))
  expect_null(gls_adaptive_control(level_discount=NULL)$discount_prior)
  expect_equal(gls_adaptive_control(discount_grid=c(.90,.95,.98,.995),discount_prior=c(1,6,2,1))$discount_prior,c(.1,.6,.2,.1))
  expect_error(gls_adaptive_control(level_discount=NULL,level_prior=1),"level_prior")
  for (bad in list(0,-1,NA,Inf,NaN,TRUE,".2",c(1,2),c(1,NA,3,4),c(1,0,3,4))) {
    expect_error(gls_adaptive_control(discount_prior=bad),"discount_prior")
    expect_error(gls_adaptive_control(level_prior=bad),"level_prior")
  }
  expect_identical(gls_adaptive_control(level_discount=NULL)$discount_grid,c(.90,.95,.98,.995))
  expect_equal(cfg$projected_scale, log(2)/qnorm(.975))
  expect_equal(cfg$level_scale,.35)
  expect_equal(cfg$level_initial_sd,.10)
  expect_equal(cfg$common_loading_penalty,1)
  for (args in list(list(),list(matched=NULL),list(likelihood="split"),
                    list(matched="GLS",level_discount=NULL),
                    list(level_discount=NULL,projected_scale=.3),
                    list(matched="RE-GLS",re_ar="learn"),
                    list(matched="RE-GLS",level_discount=1))) {
    x <- do.call(gls_adaptive_control,args)
    expect_identical(do.call(gls_adaptive_control,x),x)
  }
  expect_null(gls_adaptive_control(matched=NULL)$level_discount)
  expect_null(gls_adaptive_control(likelihood="split")$level_discount)
  expect_null(gls_adaptive_control(re_ar="learn")$level_discount)
  expect_error(gls_adaptive_control(re_ar=.2,level_discount=.5),"level_discount")
  expect_error(gls_adaptive_control(projected_scale=NULL,level_discount=.5),"level_discount")
  for (bad in list(0,-1,1.001,Inf,NA,NaN,c(.5,.5),TRUE,".5",numeric(),matrix(.4)))
    expect_error(gls_adaptive_control(level_discount=bad),"level_discount")
  for (bad in list(0,-1,Inf,NA,NaN,c(.1,.2),TRUE,".1",1e-250,1e250))
    expect_error(gls_adaptive_control(level_scale=bad),"level_scale")
})

test_that("level grid integrates a static component and Gaussian state paths", {
  z <- c(-.27,.18,.45,.3,-.1)
  grid <- c(1,.93,.6,.3)
  s <- .3
  noise <- .16
  init <- .11
  logmass <- vapply(grid,function(d) {
    t <- seq_along(z)-1
    V <- init^2 + s^2*(1-d)/d * outer(t,t,pmin) + diag(noise^2,length(t))
    -sum(log(diag(chol(V)))) - .5 * sum(z * solve(V,z))
  },0.)
  set.seed(700)
  x <- .agls_levelSplit(z,noise,grid,s,initial_sd=init)
  expect_equal(x$logmass,logmass,tolerance=1e-11)
  y <- .agls_levelSplit(z,noise,1,s)
  expect_equal(diff(y$level),rep(0,4))
})

test_that("joint count update agrees with direct integration on two rows", {
  # The same sufficient statistics apply with arbitrary NB log exposures.
  grid <- c(1,.75,.35)
  prior <- c(.22,.63,.15)
  s <- .58
  init <- .31
  obs <- c(2,9)
  base <- log(matrix(c(2,1,1,3),2))
  r <- rowSums(exp(base))
  z <- seq(-7,7,by=.07)
  weights <- outer(dnorm(z),dnorm(z))
  exact <- vapply(grid,function(d) {
    h <- outer(init*z,s*sqrt((1-d)/d)*z,"+")
    mass <- weights*dpois(obs[1],r[1]*exp(init*z))*dpois(obs[2],r[2]*exp(h))
    c(sum(mass),sum(mass*h))
  },numeric(2))
  exact <- sweep(exact,2,prior,"*")
  set.seed(517)
  state <- list(level=c(0,0),index=1L)
  draws <- matrix(0,8000,2)
  for(i in seq_len(nrow(draws))) {
    state <- .agls_levelBlock(obs,base,state$level,state$index,grid,s,log(prior),init)
    draws[i,] <- c(state$index,state$level[2])
  }
  x <- draws[-(1:200),]
  expect_equal(tabulate(x[,1],length(grid))/nrow(x),exact[1,]/sum(exact[1,]),tolerance=.025)
  expect_lt(abs(mean(x[,2])-sum(exact[2,])/sum(exact[1,])),.025)
})

test_that("two-discount training, resume and mean forecasts work in all four models", {
  set.seed(701)
  Y <- matrix(rpois(75,4),25,dimnames=list(NULL,letters[1:3]))
  g <- gls_graph(data.frame(name=letters[1:3]),diag(3)[,c(2,3,1)])
  for (m in c("GLS","RE-GLS")) for (ll in c("poisson","nb")) {
    cfg <- gls_adaptive_control(n_iter=75L,burn_mcmc=15L,n_chains=2L,seed=718,
                                matched=m,likelihood=ll)
    train <- function(control=cfg,dir=NULL,resume=FALSE)
      gls_fit_adaptive(Y,g,train_rows=2:20,control=control,checkpoint_dir=dir,
                       checkpoint_every=7L,resume=resume,max_workers=1L)
    fit <- train()
    h <- fit$chains[[1]]
    a <- h$pars
    expect_identical(dim(h$level),c(60L,19L))
    expect_equal(unname(h$level[,19]),unname(a[,"level_last"]))
    expect_true(all(a[,"level_acc"] %in% 0:1))
    expect_true(all(c("level_discount","discount","baseline_last") %in% summary(fit)$parameter))
    expect_identical("nb_size" %in% colnames(a),ll=="nb")
    freq <- gls_discount_summary(fit)
    expect_identical(sort(unique(freq$discount)),(90:99)/100)
    expect_identical(sort(unique(freq$level_discount)),(80:99)/100)
    expect_equal(nrow(freq),200)
    expect_equal(sum(freq$base_prior),1)
    expect_equal(sum(freq$base_prior[freq$discount==.95]),cfg$discount_prior[6])
    expect_equal(sum(freq$base_prior[freq$level_discount==.95]),cfg$level_prior[16])
    expect_equal(sum(freq$draws),120)
    expect_equal(sum(freq$probability),1)
    expect_gt(length(unique(freq$level_discount[freq$draws>0])),1L)
    expect_gt(length(unique(freq$discount[freq$draws>0])),1L)
    lags <- gls_discount_summary(fit,margin="lag")
    levels <- gls_discount_summary(fit,margin="level")
    expect_equal(lags$base_prior,cfg$discount_prior)
    expect_equal(levels$base_prior,cfg$level_prior)
    expect_equal(lags$probability,rowSums(matrix(freq$probability,10)))
    expect_equal(levels$probability,colSums(matrix(freq$probability,10)))
    expect_equal(nrow(gls_discount_summary(fit,TRUE,"level")),40L)
    mock <- fit
    for (i in 1:2) mock$chains[[i]]$pars[,c("discount","level_discount")] <- .95
    expect_equal(nrow(gls_discount_summary(mock,TRUE,"boundary")),0L)
    mock$chains[[1]]$pars[1:59,"level_discount"] <- .82
    expect_equal(nrow(gls_discount_summary(mock,margin="boundary")),0L)
    expect_silent(.agls_warn_boundary(mock))
    mock$chains[[1]]$pars[60,"level_discount"] <- .80
    expect_warning(.agls_warn_boundary(mock), "level 50.00% within 0.02 of 0.8")
    band <- gls_discount_summary(mock,margin="boundary")
    expect_equal(band$component,"level")
    expect_equal(band$probability,.5)
    expect_equal(band$base_prior,sum(cfg$level_prior[1:3]))
    expect_equal(nrow(gls_discount_summary(mock,margin="boundary",boundary_mass=.51)),0L)
    expect_equal(gls_discount_summary(mock,TRUE,"boundary")$chain,1L)
    mock$chains[[1]]$pars[,"discount"] <- .92
    mock$chains[[2]]$pars[1,"discount"] <- .90
    expect_warning(.agls_warn_boundary(mock),"lag 50.83%.*level 50.00%")
    expect_equal(gls_discount_summary(mock,margin="boundary")$component,c("lag","level"))
    path <- tempfile("level-sampler-")
    disk <- train(dir=path)
    restored <- train(dir=path,resume=TRUE)
    expect_identical(gls_load_draws(restored)$chains[[1]]$level,h$level)
    expect_identical(gls_load_draws(disk)$chains[[1]]$pars,a)
    expect_identical(gls_discount_summary(restored),freq)
    for (i in 1:2) {
      hits <- .agls_boundary_counts(fit$chains[[i]]$pars, cfg)
      expect_equal(disk$chains[[i]]$boundary_counts,hits)
      expect_equal(restored$chains[[i]]$boundary_counts,hits)
    }
    per <- gls_discount_summary(disk,TRUE)
    expect_equal(unname(as.vector(tapply(per$probability,per$chain,sum))),c(1,1))
    pr <- predict(fit,draws=1L,rate_moments=TRUE)
    X <- fit$lags$X[21,,drop=FALSE]
    H <- .agls_product(X,h$ell[1,],fit$layout)
    off <- .agls_product(X,h$b[1,fit$layout$terms],fit$layout) + h$b[1,fit$layout$intercept]
    w <- function(d) (1-d)/d
    mu <- exp(off+a[1,"level_last"]+H*h$beta[1,20]+
              .5*(H^2*w(a[1,"discount"])+cfg$level_scale^2*w(a[1,"level_discount"])))
    expect_equal(c(pr$mean[1,]),unname(c(mu)),ignore_attr=TRUE,tolerance=1e-10)
    expect_true(all(is.finite(pr$mean) & pr$mean>0))
    fixed <- cfg
    fixed$level_discount <- 1
    fixed$level_prior <- 1
    expect_error(train(fixed,path,TRUE))
    static <- train(fixed)
    expect_true(all(apply(static$chains[[1]]$level,1,function(x)all(x==x[1]))))
    expect_false("level_discount" %in% summary(static)$parameter)
    old <- gls_adaptive_control(n_iter=12L,n_chains=1L,matched=m,likelihood=ll,
                                projected_scale=cfg$projected_scale,level_discount=NULL)
    earlier <- train(old)
    expect_null(earlier$chains[[1]]$level)
    expect_error(gls_discount_summary(earlier),"common level")
    expect_true(all(is.finite(predict(earlier)$mean)))
  }
})

test_that("both native grid draws recover nonuniform masses without information", {
  set.seed(945)
  q <- c(.1,.65,.25)
  zero <- matrix(0,3,2)
  ws <- matrix(rep(c(.2,.05,.01),each=3),3)
  # H=0 removes the lag factor from the count likelihood. With a single
  # observation in the Gaussian split the discount has no effect either.
  b <- rep(0,4)
  n <- 5000L
  path <- split <- integer(n)
  j <- 1L
  for (i in seq_len(n)) {
    z <- .agls_rwMove(zero,zero,zero,ws,b,j,log(q))
    b <- z$beta
    path[i] <- j <- z$index
    split[i] <- .agls_levelSplit(.12,.20,c(1,.9,.5),.10,log(q))$index
  }
  expect_lt(max(abs(tabulate(path,3)/n-q)),.025)
  expect_lt(max(abs(tabulate(split,3)/n-q)),.025)
  expect_error(.agls_rwMove(zero,zero,zero,ws,b,j,log(q[-1])))
  expect_error(.agls_levelSplit(.12,.20,c(1,.9,.5),.10,c(0,NA,1)))
  expect_error(.agls_levelBlock(c(0,0,0),zero,rep(0,3),1,c(.9,.99),.10,1))
})

test_that("a pooled warning is issued once for a learned discount at its floor", {
  set.seed(911)
  Y <- matrix(rpois(75,4),25,dimnames=list(NULL,letters[1:3]))
  g <- gls_graph(data.frame(name=letters[1:3]),diag(3)[,c(2,3,1)])
  cfg <- gls_adaptive_control(n_iter=20L, burn_mcmc=10L, n_chains=2L,
                              discount_grid=c(.90,.99), discount_prior=c(1,1e-50),
                              level_discount=.8)
  train <- function(dir=NULL, resume=FALSE)
    gls_fit_adaptive(Y,g,train_rows=2:20,control=cfg,max_workers=1L,
                     checkpoint_dir=dir,checkpoint_every=6L,resume=resume)
  expect_warning(fit <- train(), "lag 100.00%")
  path <- tempfile("boundary-")
  expect_warning(train(path), "lag 100.00%")
  expect_warning(disk <- train(path,TRUE), "lag 100.00%")
  expect_equal(gls_discount_summary(fit,margin="boundary")$component,"lag")
  expect_equal(gls_discount_summary(disk),gls_discount_summary(fit))
  for (i in 1:2) disk$chains[[i]]$boundary_counts <- NULL
  expect_warning(.agls_warn_boundary(disk), "lag 100.00%")
  expect_false(any(.agls_lower_band(c(.9,.91,.92))))
})
