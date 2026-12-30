test_that("combined rescaling starts away from the singularity without a calendar",{
  set.seed(14)
  Y <- matrix(rpois(48,3),16,dimnames=list(NULL,letters[1:3]))
  gr <- gls_graph(data.frame(name=letters[1:3]),diag(3)[,c(2,3,1)])
  cfg <- gls_adaptive_control(n_iter=1,burn_mcmc=0,n_chains=1,seed=2,
            matched="GLS",projected_scale=.001,innovation_reference=.95)
  fit <- gls_fit_adaptive(Y,gr,train_rows=2:14,control=cfg,max_workers=1L)
  expect_true(all(is.finite(fit$chains[[1]]$pars)))
})

test_that("combined models retain all draws in bounded chunks with identical forecasts", {
  set.seed(921)
  z <- sample.int(100L,32,replace=TRUE)
  Y <- cbind(a=z,b=z+1L,c=z+sample.int(2L,32,replace=TRUE))
  gr <- gls_graph(data.frame(name=letters[1:3]),diag(3)[,c(2,3,1)])
  q <- matrix(cos(1:32),32)
  history <- matrix(rnorm(96),32)
  for(m in c("GLS","RE-GLS")){
    cfg <- gls_adaptive_control(n_iter=28L,burn_mcmc=9L,n_chains=2L,
           matched=m,expanded=TRUE,work_prior="adaptive",projected_scale=.3,
           innovation_reference=.95,discount_grid=c(.9,.95,.98,.995))
    go <- function(path=NULL,resume=FALSE,control=cfg)
      gls_fit_adaptive(Y,gr,q,2:30,control=control,checkpoint_dir=path,
        history=history,checkpoint_every=5L,max_workers=1L,resume=resume)
    mem <- go()
    path <- tempfile()
    disk <- go(path)
    restored <- go(path,TRUE)
    for(i in 1:2){
      index <- restored$chains[[i]]$draw_chunks
      expect_lte(max(index$sizes),5)
      expect_equal(sum(index$sizes),19)
      expect_identical(gls_load_draws(restored)$chains[[i]]$pars,mem$chains[[i]]$pars)
      if (m=="GLS") expect_true(any(mem$chains[[i]]$pars[,"path_step"]==1))
    }
    ids <- c(1L,5L,16L,21L,30L,37L)
    a <- predict(mem,rows=31:32,draws=ids,rate_moments=TRUE)
    b <- predict(restored,rows=31:32,draws=ids,rate_moments=TRUE)
    expect_identical(a,b)
    expect_error(go(path,TRUE,within(cfg,innovation_reference<-.92)))
  }
})
