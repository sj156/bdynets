test_that('centering increments match full predictor recomputation on sparse edges', {
  set.seed(55); n<-7L; d<-2L; edges<-rbind(c(1,2),c(2,4),c(3,7),c(1,6))
  data<-lpr_data(c(0,2,1,4),edges,n,c(.2,1,3,2))
  state<-list(raw=matrix(rnorm(n*d),n,d),b=rnorm(n),mu=.4)
  for(k in c(1L,5L,7L)) {
    delta<-c(.1,-.08); new<-state; new$raw[k,]<-new$raw[k,]+delta
    expect_equal(bdynets:::.lpr_eta(data,new)-bdynets:::.lpr_eta(data,state),
      bdynets:::.lpr_z_change(bdynets:::.lpr_center(state$raw),k,delta,edges),tolerance=1e-12)
    new<-state; new$b[k]<-new$b[k]+.2
    expect_equal(bdynets:::.lpr_eta(data,new)-bdynets:::.lpr_eta(data,state),
      bdynets:::.lpr_b_change(n,k,.2,edges),tolerance=1e-12)
  }
  eta<-bdynets:::.lpr_eta(data,state); h<-c(.01,-.1,.3,.04)
  expected<-sum(data$y*h-data$exposure*exp(eta)*expm1(h))
  expect_equal(bdynets:::.lpr_loglik(data,eta+h)-bdynets:::.lpr_loglik(data,eta),expected,tolerance=1e-10)
})

test_that('alignment preserves interactions and does not fit scale', {
  set.seed(4); z<-matrix(rnorm(20),10,2); z<-scale(z,scale=FALSE)
  q<-matrix(c(0,1,1,0),2,2)
  expect_equal(unname(lpr_align(z%*%q,z)),unname(z),ignore_attr=TRUE,tolerance=1e-12)
  aligned<-lpr_align(2*z,z)
  expect_equal(sum(aligned^2),4*sum(z^2),tolerance=1e-12)
})

test_that('checkpoint continuation equals an uninterrupted run across tuning boundary', {
  data<-lpr_data(c(0,2,1,0,3,1),t(combn(4,2)),4L)
  set.seed(777); original_rng<-.Random.seed
  one<-lpr_fit(data,sweeps=160,warmup=110,thin=2,seed=12)
  first<-lpr_fit(data,sweeps=90,warmup=110,thin=2,seed=12)
  path<-tempfile(); lpr_save(first,path); restored<-lpr_read(path)
  two<-lpr_continue(restored,70)
  expect_equal(one$draws,two$draws,tolerance=1e-10)
  expect_equal(one$checkpoint,two$checkpoint,tolerance=1e-10)
  expect_identical(.Random.seed,original_rng)
  expect_true(all(rowSums(one$checkpoint$state$raw^2)<=1.5^2))
  expect_equal(rowSums(one$draws$alpha),rep(0,nrow(one$draws$alpha)),tolerance=1e-12)
  altered<-two; altered$config$radius<-2
  expect_error(lpr_continue(altered,5),"target changed")
  one$checkpoint<-NULL
  expect_error(lpr_continue(one,5),'No complete restart')
})

test_that('input checks reject invalid support and exposure', {
  expect_error(lpr_data(1,matrix(c(1,1),1,2),2),'edge')
  expect_error(lpr_data(1,matrix(c(1,2),1,2),2,0),'exposures')
  expect_error(lpr_data(2,matrix(c(1,2),1,2),2,family='bernoulli'),'binary')
})

test_that("native sweeps match full likelihood recomputation and R draw order", {
  # Repeated edge and isolated node. Centering changes nonincident edges.
  edges <- rbind(c(1L,2L), c(2L,3L), c(1L,2L), c(1L,4L))
  state <- list(raw=matrix(seq(-.4,.4,length.out=15),5), b=seq(-.2,.2,.1), mu=-.5)
  steps <- c(.4,.1,.25)
  reference <- function(data, state) {
    score <- function(s) .lpr_loglik(data, .lpr_eta(data,s)) -
      sum(s$b^2)/(2*.5^2) - s$mu^2/(2*3^2)
    accept <- function(x) if (log(runif(1)) < score(x)-score(state)) x else state
    for (i in sample.int(data$n)) {
      x <- state
      x$raw[i,] <- x$raw[i,] + rnorm(3, sd=steps[1])
      if (sum(x$raw[i,]^2) <= 1) state <- accept(x)
    }
    for (i in sample.int(data$n)) {
      x <- state
      x$b[i] <- x$b[i] + rnorm(1, sd=steps[2])
      state <- accept(x)
    }
    x <- state
    x$mu <- x$mu + rnorm(1, sd=steps[3])
    accept(x)
  }
  for (data in list(lpr_data(c(2,0,3,1),edges,5,c(1,3,.1,2)),
                    lpr_data(c(1,0,0,1),edges,5,family="bernoulli"))) {
    set.seed(91)
    expected <- reference(data,state)
    seed <- .Random.seed
    set.seed(91)
    got <- .lpr_sweep(state,edges,data$y,log(data$exposure),data$family=="poisson",steps,1,.5,3)
    expect_identical(.Random.seed, seed)
    expect_equal(got$state, expected, tolerance=1e-13)
    eta <- .lpr_eta(data,expected)
    expect_equal(got$eta, eta, tolerance=1e-12)
    expect_equal(got$ll, .lpr_loglik(data,eta), tolerance=1e-12)
  }
})

test_that("native checkpoints restart exactly across thinning gaps", {
  data <- lpr_data(c(1,0,1),t(combn(3,2)),3,family="bernoulli")
  whole <- lpr_fit(data, 45, 10, 4, seed=77)
  part <- lpr_fit(data, 11, 10, 4, seed=77)
  part <- lpr_continue(lpr_continue(part, 2), 32)
  expect_identical(part$draws, whole$draws)
  expect_identical(part$checkpoint, whole$checkpoint)
  part$checkpoint$code_id <- "other"
  expect_error(lpr_continue(part, 1), "inference code changed")
})
