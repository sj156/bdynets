#!/usr/bin/env Rscript
# Standalone checks for trace transposition, rank reuse and NB restart integrity.
# All files are synthetic and live in R's temporary directory.
root <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])))
for(file in c("job.R","diagnostics.R","stream.R"))source(file.path(root,file))

set.seed(211L)
a <- matrix(rnorm(4000),ncol=4L)
cases <- list(a,round(a,1),a>0,abs(a),a*0,a[1:8,],a[1:9,],
              cbind(a,1),matrix(cumsum(c(a)),ncol=4L))
for(x in cases){
  reference <- c(Rhat=posterior::rhat(x),bulk=posterior::ess_bulk(x),tail=posterior::ess_tail(x))
  stopifnot(identical(.study_diagnostic(x),reference))
}

# Cross two batch boundaries and also test unequal chain chunk layouts.
# Count reads in this test environment to catch a silent return to scalar I/O.
check_reader <- function(chunks) {
  n <- sum(chunks[[1L]])
  width <- 67L
  ch <- length(chunks)
  sizes <- unlist(chunks)
  x <- matrix(rnorm(n*ch*width),n*ch,width)
  paths <- file.path(tempdir(),paste0("traces-",seq_len(ch)))
  for(j in seq_len(ch)){
    h <- chunks[[j]]
    row <- split(seq_len(n)+(j-1L)*n,rep(seq_along(h),h))
    writeBin(unlist(lapply(row,function(i)c(x[i,])),use.names=FALSE),paths[j])
  }
  reads <- 0L
  readBin <- function(...) {
    reads <<- reads+1L
    base::readBin(...)
  }
  reader <- .study_trace_reader
  environment(reader) <- environment()
  result <- reader(paths,width,sizes,n,ch,function(get)
    vapply(seq_len(width),function(i)c(get(i)),numeric(n*ch)))
  stopifnot(identical(result,x))
  if(all(sizes==sizes[1L]))stopifnot(reads<=ceiling(width/32)*length(sizes))
}
check_reader(list(c(10L,10L),c(10L,10L)))
check_reader(list(c(9L,9L,2L),c(6L,6L,8L)))

folder <- tempfile("nb-diagnostics-")
stopifnot(dir.create(folder))
cf <- list(n_iter=20L,burn_mcmc=0L,thin=1L,n_chains=2L,likelihood="nb",
           matched="GLS",work_prior="adaptive",discount_grid=c(.9,.95))
f <- list(control=cf,graph=list(own=c(TRUE,FALSE),delta=1),layout=list(terms=1:2),
          train_rows=1:3,draw_store=list(path=folder))
fields <- .study_scalar_fields(f)
f$chains <- lapply(1:2,function(j){
  files <- sprintf("chain-%d-block-%d.rds",j,1:2)
  paths <- file.path(folder,files)
  for(k in 1:2){
    last <- k*10L
    pars <- matrix(rnorm(length(fields)*10),10L,dimnames=list(NULL,fields))
    pars[,"discount"] <- rep(cf$discount_grid,5)
    pars[,"nb_size"] <- (j-1L)*20L+last-10L+seq_len(10L)+.25
    draws <- list(pars=pars,b=matrix(rnorm(20),10L),ell=matrix(rnorm(20),10L),
                  beta=matrix(rnorm(40),10L))
    saveRDS(list(draws=draws,chain_id=j,first_draw=last-9L,last_draw=last,
                 iteration=last),paths[k])
  }
  list(chain_id=j,draw_chunks=list(files=files,sizes=c(10L,10L),n_saved=20L,
                                  hashes=unname(tools::md5sum(paths))))
})
ids <- c(2L,6L,13L,19L,22L,26L,33L,39L)
first <- check_matched_draws(f,folder,1L,ids)
path <- file.path(folder,"diagnostics","nb-index.rds")
index <- readRDS(path)
stopifnot(identical(index$ids,ids),identical(index$size,ids+.25))
# A restart must succeed without reopening any raw draw file.
f$draw_store$path <- file.path(folder,"unavailable")
block <- ids[c(1,2,5,6)]
stopifnot(identical(check_matched_draws(f,folder,1L,ids),first),
          identical(.study_nb_lookup(f,folder,block),block+.25))
reject <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
reject(.study_nb_lookup(f,folder,1L))
other <- f
other$chains <- rev(f$chains)
reject(.study_nb_lookup(other,folder,ids))
other <- f
other$chains[[1]]$draw_chunks$hashes[1] <- "changed"
reject(.study_nb_lookup(other,folder,ids))
index$size[1L] <- index$size[1L]+1
saveRDS(index,path)
reject(.study_nb_lookup(f,folder,ids))
cat("Verified batched and irregular trace reads, nine diagnostic fixtures and NB index restart and integrity checks.\n")
