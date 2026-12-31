#!/usr/bin/env Rscript
# Exercise the full Chicago draw schedule and native scorer on two synthetic
# sites and two forecast months. No MCMC or production outputs are needed.
root <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])))
for(path in c("launch.R","stream.R","metrics.R","reporting/distribution.R",
              "reporting/groups.R","reporting/diagnostics.R"))source(file.path(root,path))
Rcpp::sourceCpp(file.path(root,"reporting","quad.cpp"),cacheDir=tempdir())

a <- study_plan(root,"full",methods="gls",host="mac-mini")
ids <- study_forecast_ids(a)
stopifnot(a$chains==8L,a$retained==20000L,identical(ids,seq.int(5L,159995L,10L)))
cfg <- list(n_chains=a$chains,n_iter=a$iterations,burn_mcmc=a$warmup,thin=a$thin,
            matched="GLS",likelihood="poisson",work_prior="adaptive",expanded=TRUE,
            projected_scale=log(2)/qnorm(.975),graph_ar=0,level_ar=0,discount_grid=c(.90,.95,.98,.995))
d <- list(Y=cbind(A=c(1,1,0),B=c(4,3,1)),tr=1L,te=2:3,time=letters[1:3],
          quality=matrix(TRUE,3,2),mask=matrix(TRUE,2,2))
# Chain j predicts Poisson(j) in every cell, giving an exact mixture benchmark.
mu <- matrix(mean(1:8),2,2,dimnames=list(NULL,colnames(d$Y)))
chunks <- lapply(0:99,function(i)as.integer(matrix(ids,ncol=8L)[20L*i+1:20,,drop=FALSE]))
p <- list(draws=ids,rows=d$te,label=cfg$matched,mean=mu,chunk_draws=chunks,chunks=.forecast_names(1:100),
          rate_moments=list(chain_mean=array(rep(1:8,each=4L),c(2L,2L,8L)),
                            max_share=8/length(ids)/mu,max_variance=0))
folder <- tempfile("chicago-report-")
stopifnot(dir.create(file.path(folder,"forecast"),recursive=TRUE))
p$chunk_sha256 <- vapply(seq_along(chunks),function(i){
  take <- chunks[[i]]
  chain <- (take-1L)%/%20000L+1L
  stopifnot(identical(chain,rep(1:8,each=20L)))
  rate <- array(rep(as.double(chain),each=4L),c(2L,2L,160L))
  path <- file.path(folder,p$chunks[i])
  saveRDS(list(rows=p$rows,label=p$label,draws=take,y=rate,lambda=rate,
               rate_moments=list(location=log(rate),variance=rate*0)),path)
  .forecast_sha(path)
},"")
verify_chunks(p,folder)

meta <- list(control=cfg,draws=ids,
    diagnostics=data.frame(parameter="tau",Rhat=1,ESS_bulk=800,ESS_tail=500),
    detail=list(terms=data.frame(term="lag",kind="mean",Rhat=1,bulk=800,tail=500),
                odds=c(1,800,500),counts=matrix(5000L,4L,8L),
                discount_splits=data.frame(Rhat=1,ESS=800,minimum_switches=20)))
x <- list(metadata=meta,prediction=p,mu=mu)
scores <- suppressMessages(chicago_scores(d,x,folder))
audit <- audit_fit(meta,scores$stability,"full")
exact <- -log(rowMeans(outer(d$Y[d$te,][d$mask],1:8,dpois)))
stopifnot(identical(scores$chains$chain,1:8),max(abs(scores$point$NLPD-exact))<1e-10,
          all(scores$totals$empirical_mean==9),audit$summary$chains==8L,
          audit$summary$kept_per_chain==20000L,audit$summary$forecasts_per_chain==2000L,
          audit$summary$forecast_chunks==100L,audit$summary$max_chunk_per_chain==20L)
# A misplaced draw must fail the per-chunk balance check.
x$prediction$chunk_draws[[1L]][1L] <- x$prediction$chunk_draws[[1L]][21L]
stopifnot(inherits(try(chicago_scores(d,x,folder),silent=TRUE),"try-error"))
cat("Verified 8 chains, 16,000 forecasts, 100 balanced chunks, mixture scores and diagnostics.\n")
