test_that("multinomial augmentation is invariant to row shifts and permits zero counts", {
  y <- matrix(c(0,2,3,0,4,0),3,2)
  z <- matrix(c(1,-5,.2,2,4,-.5),3,2)
  set.seed(12)
  a <- .agls_allocation_exposure(y,z)
  set.seed(12)
  b <- .agls_allocation_exposure(y,z+c(20,-800,700))
  expect_true(all(is.finite(a)))
  expect_equal(exp(z+a),exp(z+c(20,-800,700)+b))
  expect_equal(exp(z[1,]+a[1]),c(0,0))
  set.seed(12)
  expect_equal(rowSums(exp(z+a))[-1],rgamma(2,rowSums(y)[-1]))
})

test_that("split forecast matches the conditional probabilities and NB total law", {
  # No logit uncertainty. A common shift leaves the 1:2:3 probabilities unchanged.
  set.seed(6)
  fun <- function(center) .agls_rollingSplit(matrix(log(1:3)+center,1),matrix(0,1,3),
    diag(3),matrix(0,1,3),rep(0,3),rep(0,3),0,matrix(0,1,3),0,1,0,60,4)
  expect_equal(fun(0)$mean,matrix(c(10,20,30),1))
  expect_equal(fun(800)$rate,fun(-800)$mean)
  ns <- replicate(6000,fun(0)$draw[1,])
  expect_lt(abs(mean(colSums(ns))-60),2)
  expect_lt(abs(var(colSums(ns))-(60+60^2/4)),75)
  expect_lt(abs(cov(ns[1,],ns[2,])-10*20/4),8)
})

test_that("split fits are causal and restartable, and likelihoods stay distinct", {
  set.seed(90)
  y <- matrix(rpois(60,3),20,3)
  y[c(3,17),] <- 0
  graph <- gls_graph(data.frame(name=letters[1:3]),matrix(0,3,3))
  total <- list(slot=rep(1:2,10),x=cbind(sin(1:20),cos(1:20)),penalty=c(.25,1),size=12,huber=.2)
  cfg <- gls_adaptive_control(n_iter=20,burn_mcmc=10,n_chains=2,likelihood="split",graph_ar=0)
  run <- function(t=total,z=y,...)gls_fit_adaptive(z,graph,covariates=cbind(rep(0:1,10)),
      train_rows=2:14,control=cfg,total=t,max_workers=1,...)
  f <- run()
  p <- predict(f)
  expect_equal(p$rows,15:20)
  expect_equal(unname(rowSums(p$mean)),p$total_mean)
  expect_equal(apply(p$lambda,c(1,3),sum),matrix(p$total_mean,6,20))
  expect_true(all(is.finite(gls_forecast_summary(p,y)$log_score)))
  expect_equal(p$nb_size,rep(12,20))
  expect_equal(predict(f,rows=c(16,19))$mean,p$mean[c(2,5),])
  z <- y
  z[17:20,] <- z[17:20,]+13
  new <- predict(run(z=z))
  expect_equal(p$mean[1:3,],new$mean[1:3,])
  expect_identical(p$y[1:3,,],new$y[1:3,,])
  expect_true(any(abs(p$total_mean[4:6]-new$total_mean[4:6])>1e-6))
  expect_false(any(c("q","phi","common_rms")%in%gls_diagnostics(f)$parameter))
  ck <- tempfile()
  saved <- run(checkpoint_dir=ck,checkpoint_every=5L)
  expect_identical(predict(saved),p)
  expect_identical(predict(run(checkpoint_dir=ck,checkpoint_every=5L,resume=TRUE)),p)
  t <- total
  t$size <- 8
  expect_error(run(t,checkpoint_dir=ck,checkpoint_every=5L,resume=TRUE),"differ")
  t$huber <- NULL
  expect_true(all(is.finite(predict(run(t))$mean)))
  t$decay <- -1
  expect_error(run(t),"decay")
  expect_error(run(NULL),"total")
  expect_error(gls_fit_adaptive(y,graph,total=total),"total")
  expect_error(gls_adaptive_control(likelihood="split",level_ar=.4),"common AR")
  expect_error(predict(f,rows=21),"supplied total")
})

test_that("multinomial reference matches scalar curvature and is shift invariant", {
  set.seed(10)
  y <- matrix(rpois(60, 8), 15, 4)
  y[4,] <- 0
  h <- matrix(rnorm(60), 15, 4)
  a <- matrix(rnorm(60), 15, 4)
  path <- function(y, h, a) .agls_splitReference(y,h,a,.92,c(0,1))
  z <- path(y,h,a)
  expect_equal(z, path(y, h + rnorm(15), a + rnorm(15,sd=300)), tolerance=1e-9)
  m <- 0
  C <- 1
  for (i in 1:15) {
    R <- C/.92
    expect_equal(z$W[i],R-C,tolerance=1e-9)
    p <- function(v) {
      x <- a[i,] + v*h[i,]
      q <- exp(x-max(x))
      q/sum(q)
    }
    f <- function(v) (v-m)/R - sum(h[i,]*(y[i,]-sum(y[i,])*p(v)))
    m <- uniroot(f,c(-100,100),tol=1e-13)$root
    v <- sum(p(m)*(h[i,]-sum(h[i,]*p(m)))^2)
    C <- 1/(1/R+sum(y[i,])*v)
  }
  expect_equal(c(z$m,z$C),c(m,C),tolerance=1e-9)
  alt <- y
  alt[7:15,] <- 2*alt[7:15,]
  expect_identical(path(alt,h,a)$W[1:7],z$W[1:7])
})
