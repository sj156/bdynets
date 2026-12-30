#!/usr/bin/env Rscript
# Functional test only. All sampler, forecast and corruption fixtures live in
# the R session's temporary directory. An optional argument names the output
# root holding a reusable private bdynets library for the launched jobs.
file <- normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L]))
root <- dirname(file)
args <- commandArgs(TRUE)
if(length(args)>1L)stop("Usage: Rscript --vanilla verify-stream.R [workstation-output-root]")
source(file.path(root,"launch.R"))
if(any(Sys.getenv(study_thread_vars)!="1")){
  if(Sys.getenv("CHICAGO_TEST_REEXEC")=="yes")stop("Cannot set single-thread startup limits.")
  study_threads()
  Sys.setenv(CHICAGO_TEST_REEXEC="yes")
  rc <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(file),shQuote(args)))
  quit(save="no",status=rc)
}
source(file.path(root,"setup.R"))
source(file.path(root,"stream.R"))
cache <- if(length(args))path.expand(args[1L]) else tempdir()
ensure_study_library(root,cache)
d <- readRDS(file.path(root,"data","smoke.rds"))
for(m in c("GLS","RE-GLS")){
  cfg <- bdynets::gls_adaptive_control(n_iter=32L,burn_mcmc=16L,thin=1L,n_chains=10L,
    seed=980000L,matched=m,likelihood="poisson",expanded=TRUE,work_prior="adaptive",
    projected_scale=log(2)/qnorm(.975),discount_grid=c(.90,.95,.98,.995),
    graph_weighting=TRUE,graph_ar=0,level_ar=0,progress_every=0L)
  folder <- tempfile(paste0(m," check "))
  stopifnot(dir.create(folder))
  f <- bdynets::gls_fit_adaptive(d$Y,d$graph,d$Q,d$tr,control=cfg,max_workers=10L,
    pairs=d$pairs,lag_counts=d$lag_counts,history=d$history,
    checkpoint_dir=file.path(folder,"store"),checkpoint_every=8L)
  workers <- length(unique(vapply(f$chains,"[[",1L,"worker_pid")))
  stopifnot(length(f$chains)==10L,length(unique(vapply(f$chains,"[[",1,"seed")))==10L)
  ids <- study_forecast_ids(list(iterations=32L,warmup=16L,thin=1L,forecasts=70L,chains=10L))
  ref <- predict(f,rows=d$te,draws=ids,seed=1000000L,max_workers=1L,rate_moments=TRUE)
  run <- function(cores)predict_study(f,d,ids,1000000L,cores,folder,block_limit=3L)
  p <- run(10L)
  verify_chunks(p,folder)
  stopifnot(identical(lengths(p$chunk_draws),c(30L,30L,10L)),
            isTRUE(all.equal(ref$mean,p$mean,tolerance=1e-10)),
            isTRUE(all.equal(ref$rate_moments$max_share,p$rate_moments$max_share,tolerance=1e-10)),
            isTRUE(all.equal(ref$rate_moments$chain_mean,p$rate_moments$chain_mean,tolerance=1e-10)))
  for(i in seq_along(p$chunks)){
    z <- readRDS(file.path(folder,p$chunks[i]))
    j <- match(z$draws,ref$draws)
    stopifnot(identical(z$draws,p$chunk_draws[[i]]),identical(z$y,ref$y[,,j]),
              identical(z$lambda,ref$lambda[,,j]),
              identical(z$rate_moments$location,ref$rate_moments$location[,,j]),
              identical(z$rate_moments$variance,ref$rate_moments$variance[,,j]))
  }
  stopifnot(identical(run(1L),p))
  dest <- tempfile("portable copy ")
  collect_chunks(p,folder,dest)
  verify_chunks(p,dest)
  damaged <- file.path(dest,p$chunks[1L])
  cat("test",file=damaged,append=TRUE)
  stopifnot(inherits(try(verify_chunks(p,dest),silent=TRUE),"try-error"))
  cat(m,"passed with",workers,"distinct sampler processes for 10 chains. Checked draw IDs,",
      "synchronized forecasts, restart, portable copy and corruption detection.\n")
  if(workers!=10L)warning("This host did not demonstrate ten simultaneous workers.")
}
