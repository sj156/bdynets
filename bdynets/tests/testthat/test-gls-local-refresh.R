test_that("local reference correction gives the exact joint transition on a finite prior", {
  # Two independent atoms per edge make the complete four-state transition
  # matrix available in closed form. The real sampler draws from a continuous
  # joint prior using the same independence proposal.
  set.seed(321)
  cfg <- gls_control(discount_grid=.7,discount_update="collapsed",local_prior_refresh=TRUE)
  Y <- matrix(c(2,1,2,2,3,2),3L,2L)
  X <- matrix(c(.3,-1.2,.4,.1,.8,-.4),3L,2L)
  RNB <- matrix(9,3L,2L)
  pairs <- data.frame(target=1:2,source=c(2L,1L))
  ids <- split(1:2, 1:2)
  base <- matrix(log(2),3L,2L)
  beta <- matrix(c(.2,-.8,.9),ncol=1)
  attr(beta,"initial") <- .2
  states <- as.matrix(expand.grid(1:2,1:2))
  mass <- c(.35,.65)
  edge_B <- c(.05,-.4); edge_L <- c(.04,.75); edge_u <- c(.1,2)
  state <- function(j) {
    B <- edge_B[j]; L <- matrix(edge_L[j],ncol=1L)
    H <- bdynets:::build_network_array(X,pairs,L,1L,2L)
    offset <- base + bdynets:::static_network(X,pairs,B)
    ref <- bdynets:::reference_path(Y,H,offset,.7,cfg)
    list(B=B,L=L,u=edge_u[j],H=H,offset=offset,ref=ref)
  }
  states_info <- lapply(seq_len(4L), function(i) state(states[i,]))
  log_nb <- sapply(states_info, function(s) {
    mu <- exp(s$offset+bdynets:::network_contribution(s$H,beta))
    colSums(dnbinom(Y, size=RNB, mu=mu, log=TRUE))
  })
  log_factor <- vapply(states_info, function(s)
    sum(dnorm(diff(c(attr(beta,"initial"),as.numeric(beta))),sd=sqrt(s$ref$W),log=TRUE)),numeric(1))
  target <- exp(colSums(log_nb)+log_factor) * apply(states,1L,function(j)prod(mass[j]))
  target <- target / sum(target)
  transition <- matrix(0,4L,4L)
  for (i in seq_len(4L)) {
    for (j in setdiff(seq_len(4L),i)) {
      p <- numeric(2L)
      for (a in 1:2) {
        flipped <- states[i,]; flipped[a] <- 3L - flipped[a]
        other <- which(rowSums(states != matrix(flipped,4,2,byrow=TRUE))==0)
        swap <- mass[flipped[a]] * min(1,exp(log_nb[a,other]-log_nb[a,i]))
        p[a] <- if (states[i,a] == states[j,a]) 1-swap else swap
      }
      transition[i,j] <- prod(p) * min(1,exp(log_factor[j]-log_factor[i]))
    }
    transition[i,i] <- 1-sum(transition[i,])
  }
  expect_equal(target * transition, t(target * transition), tolerance=1e-12)
  local_mocked_bindings(.gls_local_draw=function(n,...) {
    j <- sample.int(2L,n,replace=TRUE,prob=mass)
    list(B=edge_B[j],L=edge_L[j],u=edge_u[j])
  }, .package="bdynets")
  n <- 1500L
  for (i in seq_len(4L)) {
    dest <- replicate(n, {
      s <- do.call(bdynets:::.gls_refresh_local,c(list(Y=Y,RNB=RNB,X=X,pairs=pairs,
        ids=ids,beta=beta,discount=.7,v=1,affinity_sq=c(1,1),cfg=cfg),states_info[[i]]))
      match(s$u[1],edge_u) + 2L*(match(s$u[2],edge_u)-1L)
    })
    freq <- tabulate(dest,nbins=4)/n
    p <- transition[i,]
    expect_true(all(abs(freq-p) <= 5.5*sqrt(p*(1-p)/n) + 1/n))
  }
})

test_that("partial local refresh resumes after a checkpoint with exact state and counters", {
  tmp <- tempfile()
  on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
  set.seed(353)
  graph <- gls_grid(2L)
  Y <- matrix(rpois(12L*nrow(graph$edges),3L),12L)
  cfg <- gls_control("smoke", discount_update="collapsed",local_prior_refresh=TRUE,
    n_chains=1L,n_iter=12L,burn_mcmc=4L,thin=1L,parallel_chains=FALSE,
    affinity_model="graph_laplace",startup_min_static_accepts=0L,startup_min_static_acceptance=0)
  fit <- function(dir=NULL,resume=FALSE)
    gls_fit_general(Y,graph,matrix(numeric(),12L,0L),control=cfg,
      checkpoint_dir=dir,checkpoint_every=3L,chunk_size=2L,resume=resume)
  full <- fit()
  commit <- bdynets:::.gls_commit_chain
  expect_error(with_mocked_bindings(fit(tmp),.gls_commit_chain=function(record,dir){
    commit(record,dir)
    if(record$iteration==6L) stop("test interruption")
  },.package="bdynets"),"test interruption")
  resumed <- gls_load_draws(fit(tmp,TRUE))
  for (k in setdiff(names(full$chains[[1L]]),c("elapsed","worker_pid")))
    expect_identical(full$chains[[1L]][[k]],resumed$chains[[1L]][[k]],info=k)
  expect_gt(resumed$chains[[1L]]$local_refresh_edges,0)
})

test_that("a multiround local refresh keeps effects and reference caches synchronized", {
  set.seed(191)
  cfg <- gls_control(discount_update="collapsed", local_prior_refresh=TRUE)
  n <- 8L; k <- 4L
  Y <- matrix(rpois(n*k,3),n,k)
  X <- matrix(rnorm(n*k),n,k)
  pairs <- data.frame(source=c(1L,1L,2L,4L,3L,4L),target=c(1L,3L,3L,3L,4L,4L))
  ids <- split(seq_len(nrow(pairs)), pairs$target)
  baseline <- matrix(log(3),n,k)
  beta <- matrix(rnorm(n),ncol=1L)
  attr(beta,"initial") <- -.2
  L <- matrix(rnorm(nrow(pairs),sd=.04),ncol=1L)
  B <- rnorm(nrow(pairs),sd=.1)
  H <- bdynets:::build_network_array(X,pairs,L,1L,k)
  offset <- baseline + bdynets:::static_network(X,pairs,B)
  ref <- bdynets:::reference_path(Y,H,offset,.96,cfg)
  init <- list(B=B,L=L,u=rep(1,nrow(pairs)),H=H,offset=offset,ref=ref)
  accepted <- FALSE
  for (i in seq_len(10L)) {
    next_state <- do.call(bdynets:::.gls_refresh_local, c(init,list(Y=Y,RNB=matrix(50,n,k),X=X,
      pairs=pairs,ids=ids,beta=beta,discount=.96,v=.04,affinity_sq=rep(.8,nrow(pairs)),cfg=cfg)))
    cache_H <- bdynets:::build_network_array(X,pairs,next_state$L,1L,k)
    cache_offset <- baseline + bdynets:::static_network(X,pairs,next_state$B)
    expect_equal(next_state$H,cache_H,tolerance=1e-12)
    expect_equal(next_state$offset,cache_offset,tolerance=1e-12)
    expect_equal(next_state$ref,bdynets:::reference_path(Y,cache_H,cache_offset,.96,cfg),tolerance=1e-10)
    accepted <- accepted || next_state$accepted_block > 0L
    init <- next_state[names(init)]
  }
  expect_true(accepted)
})

test_that("the edge prior refresh is opt-in for general discount fits", {
  expect_false(gls_control()$local_prior_refresh)
  expect_error(gls_control(local_prior_refresh=TRUE), "collapsed discount")
  expect_error(gls_control(discount_update="collapsed", local_prior_refresh=NA), "TRUE or FALSE")
  expect_error(gls_control(factor_evolution="unit", discount_update="collapsed",
                           local_prior_refresh=TRUE), "discount factor evolution")
})

test_that("a static checkpoint retains the legacy control hash", {
  root <- tempfile()
  on.exit(unlink(root, recursive=TRUE), add=TRUE)
  Y <- matrix(as.numeric(c(2,1,0,2,3,2,3,1,2,2,0,1)),ncol=2L)
  X <- log1p(Y)
  Q <- matrix(numeric(),nrow(Y),0L)
  pairs <- data.frame(target=1:2,source=2:1,affinity=c(.8,.8))
  cfg <- gls_control("smoke",n_iter=6L,burn_mcmc=2L,thin=1L,n_chains=1L,
                     parallel_chains=FALSE)
  fit <- gls_static_forecast(Y,X,Q,pairs,1:4,5:6,cfg,checkpoint_dir=root)
  cfg$hybrid_sampler <- cfg$discount_update <- cfg$local_prior_refresh <- cfg$global_scale_interweave <-
    cfg$global_scale_transport <- cfg$factor_shift <- cfg$local_scale_transport <- NULL
  prior_inputs <- list(engine="static-finite-shape-elliptical-slice-v1",Y=Y,X=X,
                       Q=Q,pairs=pairs,train=1:4,test=5:6,control=cfg)
  expect_identical(readRDS(file.path(root,"run.rds"))$settings$data_control,
                   digest::digest(prior_inputs,algo="sha256"))
})
