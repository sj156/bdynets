test_that("frozen two-region maps reverse with the exact regression determinant",{
  set.seed(8802)
  k <- 2L; p <- 2L; m <- 4L
  d <- list(layout=.agls_layout(.agls_dictionary(k,1L,NULL),k),covariates=matrix(0,6,p))
  pilot <- function(j) {
    nr <- 200L
    L <- matrix(rnorm(nr*m,sd=.04),nr,m)
    L[,1] <- L[,1]+.55*j
    list(b=matrix(rnorm(nr*(m+k),sd=.3),nr),ell=L,calendar=matrix(rnorm(nr*p*k,sd=.2),nr),
         pars=cbind(history_slope=rnorm(nr)))
  }
  groups <- list(pilot(1),pilot(1.5))
  F <- .agls_bridge_factory(d,groups)
  expect_error(.agls_bridge_factory(d,groups[1]),"two pilot")
  expect_error(.agls_bridge_factory(d,list(groups[[1]],list())),"Invalid pilot")
  x <- c(rnorm(m,sd=.1),.48,rnorm(m-1,sd=.05),rnorm(k+p*k+1,sd=.2))
  unp <- function(v) list(B=v[1:4],L=v[5:8],alpha=v[9:10],gamma=matrix(v[11:14],2),slope=v[15])
  pack <- function(a)c(a$B,a$L,a$alpha,a$gamma,a$slope)
  for(colour in c(TRUE,FALSE))for(sgn in c(1,-1)){
    x[5:8] <- abs(x[5:8])*sgn
    a <- F(unp(x),1,2,colour)
    expect_null(names(a$slope))
    b <- F(a,2,1,colour)
    expect_equal(unname(pack(b)),x,tolerance=1e-9)
    expect_equal(a$jac,-b$jac,tolerance=1e-9)
    J <- sapply(seq_along(x),function(i){
      u <- as.numeric(seq_along(x)==i)*1e-6
      (pack(F(unp(x+u),1,2,colour))-pack(F(unp(x-u),1,2,colour)))/2e-6
    })
    expect_equal(unname(a$jac),as.numeric(determinant(J)$modulus),tolerance=1e-6)
  }
})

test_that("mode proposals keep the same target and checkpoint signature",{
  set.seed(29851)
  graph <- gls_grid(2L)
  y <- matrix(rpois(200,4),25,8)
  q <- matrix(sin(1:25),25,1)
  hist <- matrix(rnorm(200),25,8)
  cfg <- gls_adaptive_control(n_iter=32,burn_mcmc=16,n_chains=2,
             expanded=TRUE,likelihood="poisson",matched="GLS",work_prior="adaptive")
  run <- function(...)gls_fit_adaptive(y,graph,q,train_rows=2:22,history=hist,control=cfg,max_workers=1,...)
  a <- run()
  groups <- lapply(a$chains,function(h)h[c("b","ell","calendar","pars")])
  dir <- tempfile()
  b <- run(mode_groups=groups)
  c1 <- run(mode_groups=groups,checkpoint_dir=dir,checkpoint_every=8)
  c2 <- run(mode_groups=groups,checkpoint_dir=dir,checkpoint_every=8,resume=TRUE)
  expect_identical(gls_load_draws(c1)$amplitude,b$amplitude)
  expect_identical(gls_load_draws(c2)$amplitude,b$amplitude)
  expect_true(all(is.finite(b$amplitude)))
  expect_true(all(is.finite(predict(b,rows=23:24,draws=1:4,max_workers=1)$mean)))
  expect_error(run(mode_groups=rev(groups),checkpoint_dir=dir,checkpoint_every=8,resume=TRUE))
  cfg$matched <- "RE-GLS"
  expect_error(run(mode_groups=groups),"expanded matched Poisson GLS")
})
