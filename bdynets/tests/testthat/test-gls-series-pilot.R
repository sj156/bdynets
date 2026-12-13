test_that("collapsed study probabilities match a dense Gaussian likelihood", {
  y <- matrix(c(-1, 0, 2, 1, 3, 0), 3L)
  h <- matrix(c(1, 0, 2, -1, 0, 0.1), 3L)
  w <- matrix(1:6 / 4, 3L)
  prior <- c(.25, .75)
  refs <- lapply(c(.02, .2), function(v) list(W = array(v * 1:3, c(1,1,3))))
  design <- rbind(diag(h[,1]), diag(h[,2]))
  lik <- vapply(refs, function(ref) {
    path <- 1 + cumsum(as.numeric(ref$W))
    cov <- outer(path, path, pmin)
    V <- diag(1/as.vector(w)) + design %*% cov %*% t(design)
    exp(-drop(crossprod(as.vector(y),solve(V,as.vector(y))))/2)/sqrt(det(V))
  }, numeric(1))
  set.seed(9)
  x <- .gls_study_collapsed_step(y, h, w, refs, prior)
  expect_equal(x$probability, prior * lik/sum(prior * lik), tolerance=1e-10)
  expect_identical(dim(x$beta), c(4L, 1L))
  expect_true(all(is.finite(x$beta)))
})

test_that("frozen and separated discount chains fail mixing checks", {
  x <- cbind(rep(.9,10),rep(.95,10))
  expect_equal(.gls_rank_diagnostics(x), c(Inf,0,0))
  fit <- list(discount=c(x),chain_id=rep(1:2,each=10))
  t <- .gls_discount_summary(data.frame(ParameterType="discount"),fit,list())
  expect_equal(t$DiscountChanges,"0|0")
  expect_equal(t$DiscountOccupancy,"0.9=10|0.95=10")
})

test_that("calendar pooling keeps slopes local and learns a scale per column", {
  set.seed(725)
  g <- cbind(rep(0,20), rep(c(-1,1),10))
  state <- .gls_pooling_initial(matrix(2,8,20))
  state <- .gls_calendar_update(state,g,1)
  prior <- .gls_baseline_conditional(state)
  expect_length(prior$mean, 3L)
  expect_identical(dim(prior$precision), c(20L,3L))
  expect_true(prior$precision[1,2]>prior$precision[1,3])
  expect_equal(prior$precision[,1],state$precision[,1])
  expect_equal(prior$precision[1,-1],1/state$calendar_variance)
  expect_equal(gls_control("smoke",baseline_pooling="adaptive")$discount_update,"collapsed")
  expect_equal(gls_control("smoke",baseline_pooling="adaptive",discount_update="conditional")$discount_update,"conditional")
  for (control in list(gls_control, gls_study_control)) {
    expect_error(control(seasonal_pooling="hierarchical"),"adaptive")
    expect_error(control("smoke",baseline_pooling="adaptive",seasonal_pooling="other"),"seasonal_pooling")
    for (mode in c("hierarchical","shared","independent"))
      expect_silent(control("smoke",baseline_pooling="adaptive",seasonal_pooling=mode))
  }
})

test_that("only explicit sensitivity fits depart from hierarchical pooling", {
  for (mode in c("shared","independent","hierarchical")) {
    cfg <- gls_study_control("smoke",baseline_pooling="adaptive",seasonal_pooling=mode)
    design <- gls_study_design(cfg)
    z <- gls_fit_study(gls_simulate_grid(0.1,design),design,cfg)
    expect_identical(all(z$gamma[,1,]==z$gamma[,2,]),mode=="shared")
    expect_identical(ncol(z$baseline_global_scale)>1,mode=="hierarchical")
    graph <- gls_grid(2L)
    set.seed(27)
    Y <- matrix(rpois(14*nrow(graph$edges),3),14)
    control <- gls_control("smoke", baseline_pooling="adaptive",seasonal_pooling=mode,
      n_iter=10L,burn_mcmc=2L,n_chains=1L,parallel_chains=FALSE,progress_every=0L)
    g <- gls_fit_general(Y,graph,cbind(trend=seq_len(14)/14),control=control)
    expect_identical(all(g$gamma[,1,]==g$gamma[,2,]),mode=="shared")
    expect_identical(ncol(g$baseline_global_scale)>1,mode=="hierarchical")
  }
})
