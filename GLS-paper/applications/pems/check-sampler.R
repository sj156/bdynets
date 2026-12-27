# Run from the repository root with the package installed from this checkout.
library(bdynets)
local({
  here <- "GLS-paper/applications/pems"
  source(file.path(here,"gls/baseline.R"),local=TRUE)
  source(file.path(here,"data.R"),local=TRUE)
  root <- tempfile("PeMS restart ")
  dir.create(root)
  on.exit(unlink(root,recursive=TRUE))

  # Compare the Schur draw with one dense Cholesky draw using the same
  # innovations. Order local coefficients by target, then the shared terms.
  set.seed(123)
  n <- 8L
  k <- 2L
  pairs <- data.frame(target=c(1,2,1),source=c(1,2,2))
  Q <- matrix(rnorm(n*2),n,dimnames=list(NULL,c("q1","q2")))
  R <- matrix(rnorm(n*k),n)
  X <- matrix(rnorm(n*k),n)
  Y <- matrix(rpois(n*k,10),n)
  target <- matrix(rnorm(n*k),n)
  weight <- matrix(runif(n*k,.2,2),n)
  engine <- pems_sampler(Y,Q,seq_len(n),R,pairs,root)
  sampler <- environment(engine$update_general_targets_with_reference)$regression
  D <- rbind(cbind(1,Q,X,0,0,0,0,1,Q,R[,1]),cbind(0,0,0,0,0,1,Q,X[,2],1,Q,R[,2]))
  P <- crossprod(D,D*c(weight))+diag(c(2,16,16,4,6,3,16,16,5,1/9,1,1,1))
  h <- crossprod(D,c(weight*target))
  h[10] <- h[10]+log(mean(Y))/9
  set.seed(42)
  noise <- rnorm(13)
  expected <- c(solve(P,h)+backsolve(chol(P),noise[c(5:13,1:4)]))
  set.seed(42)
  z <- sampler(X,pairs,target,weight,c(2,3),1/(4:6))
  actual <- c(z$alpha[1]-z$b[1],z$gamma[1,]-z$b[-1],z$B[c(1,3)],z$alpha[2]-z$b[1],z$gamma[2,]-z$b[-1],z$B[2],z$b,z$rho)
  stopifnot(max(abs(actual-expected))<1e-10,max(abs(c(z$offset)-D%*%expected))<1e-10)

  # A real two-lag run must restore the adaptive shrinkage, trace, accepted
  # state and RNG after restarting from a partially written chain.
  panel <- pems_data(file.path(here,"workstation/pems-orange-county-workdays.zip"),
                     pems_profile("smoke"))
  x <- panel$workday
  Y <- x$Y
  colnames(Y) <- x$series_labels
  Q <- x$covariates
  colnames(Q) <- paste0("calendar",seq_len(ncol(Q)))
  graph <- gls_graph(data.frame(name=colnames(Y)),x$graph$A)
  tr <- x$split$train
  cfg <- gls_control("quick",n_chains=1L,parallel_chains=FALSE,n_iter=12L,
    backend="cpp", selection=bdynets:::.gls_launcher_selection(), nb_size_prior=bdynets:::.gls_launcher_prior(), dss_weight="fisher",
    burn_mcmc=6L,thin=1L,initial_loading_sd=.0025,static_target_block_size=2L,
    static_pcn_initial_step=.25,discount_grid=(2:9)/10,discount_update="collapsed",
    factor_shift=TRUE,local_scale_transport=TRUE,interweave_steps=2L,affinity_model="graph_laplace",
    global_scale_transport=TRUE,global_scale_interweave=TRUE,state_block_substeps=2L,
    progress_every=0L)
  run <- function(name,interrupt=FALSE,resume=FALSE) {
    path <- file.path(root,name)
    dir.create(path,showWarnings=FALSE)
    e <- pems_sampler(Y,Q,tr,panel$history$recent,x$pairs,path)
    if (interrupt) e$.gls_commit_chain <- function(record,dir) {
      bdynets:::.gls_commit_chain(record,dir)
      if (record$iteration==8L) stop("test interruption")
    }
    e$gls_fit_general(Y,graph,cbind(Q,time=seq_len(nrow(Y))),tr,pairs=x$pairs,
      lag_counts=list("1"=x$lag1_counts,"480"=x$lag480_counts),control=cfg,
      checkpoint_dir=file.path(path,"checkpoints"),checkpoint_every=4L,
      chunk_size=3L,resume=resume)
  }
  direct <- run("direct")
  error <- tryCatch(run("restart",interrupt=TRUE),error=conditionMessage)
  stopifnot(identical(error,"test interruption"))
  resumed <- run("restart",resume=TRUE)
  fields <- c("B","L","alpha","gamma","beta_path","discount","tau","chi","network_rms",if (!is.null(direct$control$nb_size_prior)) "nb_size")
  trace <- function(name) readRDS(file.path(root,name,"trace-1.rds"))
  draws <- gls_read_general_draws(direct,fields)
  stopifnot(is.null(draws$nb_size) || (all(draws$nb_size>0) && sd(draws$nb_size)>0),
            identical(draws,gls_read_general_draws(resumed,fields)),
            identical(trace("direct"),trace("restart")),
            identical(direct$chains[[1]]$coefficient_trace,resumed$chains[[1]]$coefficient_trace))
  message("PeMS dense draw and interrupted-chain checks passed.")
})
