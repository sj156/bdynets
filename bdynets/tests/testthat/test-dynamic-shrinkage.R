test_that("scale conditionals have the analytically truncated law", {
  set.seed(7203)
  for (a in c(.02,1.2,36,1000)){
    L <- rep(sqrt(2*a/12),12)
    c0 <- .25
    t <- replicate(2000,.agls_draw_loading_scale(L,rep(1,12),c0,c0/2))
    expect_true(all(is.finite(t) & t>0 & t<=c0))
    q <- exp(pgamma(a/t^2,5.5,lower.tail=FALSE,log.p=TRUE)-
             pgamma(a/c0^2,5.5,lower.tail=FALSE,log.p=TRUE))
    expect_lt(abs(mean(q)-.5),.03)
    expect_lt(abs(mean(q^2)-1/3),.03)
  }
  expect_true(.agls_draw_loading_scale(.1,.25,.25,.2)>0)
})

test_that("joint grid scores include all normalizers and Jacobians",{
  set.seed(885)
  w <- (1-c(.90,.95,.98,.995))/c(.90,.95,.98,.995)
  L <- rnorm(12)/25; s <- runif(12,.1,.6)
  b <- rnorm(17)/4; n <- length(b)-1L; m <- length(L)
  c0 <- .25
  target <- function(i,b,L,c) {
    if(c>c0)return(-Inf)
    sum(dnorm(diff(b),0,sqrt(w[i]),log=TRUE))+dnorm(b[1],log=TRUE)+
      sum(dnorm(L,0,s*c,log=TRUE))-.5*sum((L*sqrt(w[i])/.03)^4)-log(c0)
  }
  for (i in 1:4)for (ce in c(.01,.13,.24)) {
    g <- .agls_shrink_grid(b[1],ce,c0,w,i)
    for(j in 1:4){
      r <- g$r[j]
      delta <- target(j,b*r,L/r,ce/r)-target(i,b,L,ce)+(n-m)*log(r)
      # The direct expression subtracts large log densities for tiny ce.
      # Check absolute log-ratio error even when the true ratio is near 0.
      if (is.finite(delta)) expect_lt(abs(g$logp[j]-g$logp[i]-delta),1e-10)
      else expect_identical(g$logp[j],-Inf)
    }
  }
})

test_that("both dynamic shrinkage fits recover after an actual interruption",{
  expect_error(gls_adaptive_control(dynamic_shrinkage=TRUE),"innovation_reference")
  expect_error(gls_adaptive_control(dynamic_shrinkage=NA),"dynamic_shrinkage")
  expect_null(gls_adaptive_control()$dynamic_shrinkage)
  set.seed(124)
  x <- sample(10:60,28,replace=TRUE)
  Y <- cbind(a=x,b=x+1L,c=x+sample(1:4,28,replace=TRUE))
  g <- gls_graph(data.frame(name=letters[1:3]),diag(3)[,c(2,3,1)])
  q <- matrix(cos(1:28),28)
  for(m in c("GLS","RE-GLS")){
    cfg <- gls_adaptive_control(n_iter=40L,burn_mcmc=10L,n_chains=1L,seed=191,
           matched=m,expanded=TRUE,work_prior="adaptive",projected_scale=.3,
           innovation_reference=.95,dynamic_shrinkage=TRUE)
    go <- function(path=NULL,resume=FALSE,control=cfg)
      gls_fit_adaptive(Y,g,q,2:26,control=control,checkpoint_dir=path,
        checkpoint_every=5L,max_workers=1L,resume=resume)
    base <- go()
    path <- tempfile()
    original <- .gls_commit_chain
    expect_error(testthat::with_mocked_bindings(go(path),.gls_commit_chain=function(record,dir){
      original(record,dir)
      if(record$iteration==15L)stop("break early")
    },.package="bdynets"),"break early")
    f <- go(path,TRUE)
    h <- gls_load_draws(f)$chains[[1]]
    for(k in c("pars","b","ell","beta"))expect_identical(h[[k]],base$chains[[1]][[k]])
    expect_true(all(h$pars[,"loading_scale"]>0 & h$pars[,"loading_scale"]<.25))
    expect_true(sd(h$pars[,"loading_scale"])>0)
    expect_equal(h$pars[,"innovation_ratio"],h$pars[,"loading_scale"]*sqrt(1/h$pars[,"discount"]-1))
    expect_identical(predict(f,rows=27:28),predict(base,rows=27:28))
    expect_error(go(path,TRUE,within(cfg,dynamic_shrinkage<-FALSE)))
  }
})

test_that("a rejected first loading move leaves a valid scale on cold starts",{
  set.seed(14)
  Y <- matrix(rpois(48,3),16,dimnames=list(NULL,letters[1:3]))
  graph <- gls_graph(data.frame(name=letters[1:3]),diag(3)[,c(2,3,1)])
  for(m in c("GLS","RE-GLS")){
    cfg <- gls_adaptive_control(n_iter=1,burn_mcmc=0,n_chains=1,seed=1L,matched=m,
      projected_scale=1e-6,innovation_reference=.95,dynamic_shrinkage=TRUE)
    f <- gls_fit_adaptive(Y,graph,train_rows=2:14,control=cfg,max_workers=1L)
    v <- gls_load_draws(f)$chains[[1]]$pars[,"loading_scale"]
    expect_true(length(v)==1L && v>0 && v<=.25)
  }
})
