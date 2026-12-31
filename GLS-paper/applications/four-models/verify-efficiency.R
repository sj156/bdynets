#!/usr/bin/env Rscript
# No packages are built or fitted. Exercise the production paths on disposable data.
root <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])))
for(file in c("launch.R","competitors.R","job.R","metrics.R","stream.R"))
  source(file.path(root,file))
reject <- function(expr)stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
set.seed(13579L)
n <- 35L
k <- 53L
D <- 23L
ok <- matrix(runif(n*k)>.12,n,k)
d <- list(te=seq_len(n),time=seq_len(n),mask=ok,quality=ok,Y=matrix(rpois(n*k,8),n,k))
batches <- list(seq(1L,21L,2L),seq(2L,16L,2L),c(18L,20L,22L,23L))
for(law in c("nb","poisson")){
  folder <- tempfile("score-test-")
  stopifnot(dir.create(file.path(folder,"forecast"),recursive=TRUE))
  mu <- array(runif(n*k*D,1,10),c(n,k,D))
  size <- if(law=="nb")seq(.5,9,length.out=D)
  y <- array(if(is.null(size))rpois(length(mu),mu) else
    rnbinom(length(mu),mu=mu,size=rep(size,each=n*k)),dim(mu))
  p <- list(rows=d$te,label="fixture",mean=apply(mu,1:2,mean),draws=seq_len(D),
            chunks=.forecast_names(seq_along(batches)),chunk_draws=batches,likelihood=law)
  paths <- file.path(folder,p$chunks)
  for(i in seq_along(batches)){
    ix <- batches[[i]]
    saveRDS(list(rows=d$te,label=p$label,draws=ix,lambda=mu[,,ix],y=y[,,ix],
                 nb_size=size[ix]),paths[i])
  }
  p$chunk_sha256 <- vapply(paths,.forecast_sha,"",USE.NAMES=FALSE)
  ans <- posterior_scores(d,p,folder,2L)
  direct <- dist_scores(d$Y[ok],matrix(y,n*k)[ok,],matrix(mu,n*k)[ok,],size)
  totals <- dist_scores(rowSums(d$Y*ok),vapply(seq_len(D),function(i)rowSums(y[,,i]*ok),numeric(n)))
  stopifnot(isTRUE(all.equal(ans$point[ok,],direct,check.attributes=FALSE)),
            isTRUE(all.equal(ans$totals[names(totals)[1:6]],totals[1:6],check.attributes=FALSE)))
  files <- list.files(file.path(folder,"scores"),pattern="[.]rds$",recursive=TRUE,full.names=TRUE)
  stopifnot(length(files)>2L)
  saved <- file.info(files[-2L])$mtime
  stopifnot(file.remove(files[2L]),identical(ans,posterior_scores(d,p,folder,1L)),
            identical(saved,file.info(files[-2L])$mtime),
            identical(ans,posterior_scores(d,p,folder,1L)))
  # An intact score cache must not conceal a damaged forecast, or vice versa.
  cat("damaged",file=paths[1L],append=TRUE)
  reject(posterior_scores(d,p,folder,1L))
  batch <- readRDS(files[1L])
  batch$data[[1]]$median[1L] <- -1
  saveRDS(batch,files[1L])
  # Recreate the original forecast and hash before testing batch corruption.
  ix <- batches[[1L]]
  saveRDS(list(rows=d$te,label=p$label,draws=ix,lambda=mu[,,ix],y=y[,,ix],
               nb_size=size[ix]),paths[1L])
  reject(posterior_scores(d,p,folder,1L))
}

# Simulate a downstream edit. Inference and forecast files must survive.
a <- study_plan(root,"run-divvy","smoke",methods="gls")
src <- study_sources(root)
modified <- function(file) {
  changed <- src
  changed[file] <- paste0(changed[file],"x")
  keys <- study_keys(changed,a$method)
  transform(a,code=keys$code,fit_key=keys$fit,diagnostic_key=keys$diagnostic,
            forecast_key=keys$forecast,score_key=keys$score,
            signature=study_signature(keys$code,profile,job,sha256))
}
stopifnot(identical(a$signature,modified("neural/engine.R")$signature),
          identical(a$signature,modified("count/engine.R")$signature))
folder <- tempfile("restart-test-")
dir.create(folder)
prepare_job(a,folder)
for(stage in c("chainstore","diagnostics","forecast","scores"))dir.create(file.path(folder,stage))
reject(prepare_job(modified("job.R"),folder))
prepare_job(modified("metrics.R"),folder)
stopifnot(all(dir.exists(file.path(folder,c("chainstore","diagnostics","forecast")))),
          !dir.exists(file.path(folder,"scores")))
prepare_job(modified("diagnostics.R"),folder)
stopifnot(!dir.exists(file.path(folder,"diagnostics")),dir.exists(file.path(folder,"forecast")))
prepare_job(modified("stream.R"),folder)
stopifnot(!dir.exists(file.path(folder,"forecast")),dir.exists(file.path(folder,"chainstore")))
cat("Verified masked and synchronized scores, uneven blocks, partial restarts, cache integrity and stage isolation.\n")
