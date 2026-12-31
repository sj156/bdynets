#!/usr/bin/env Rscript
# Run the real queue with synthetic data and short eight-chain controls.
# Exercise automatic scheduling without touching any application results.
script <- normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L]))
root <- dirname(script)
args <- commandArgs(TRUE)
if(length(args)>1L)stop("Supply an optional library cache directory.")
source(file.path(root,"launch.R"))
if(any(Sys.getenv(study_thread_vars)!="1")){
  if(Sys.getenv("FOUR_VERIFY")=="yes")stop("Could not set thread limits.")
  study_threads()
  Sys.setenv(FOUR_VERIFY="yes")
  rc <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(script),shQuote(args)))
  quit(save="no",status=rc)
}
for(file in c("competitors.R","setup.R","diagnostics.R","metrics.R","stream.R","job.R"))
  source(file.path(root,file))
cache <- if(length(args))path.expand(args[1L]) else tempdir()
ensure_study_library(root,cache)
plan <- study_plan(root,"run-divvy",methods=study_bayes)
fixture <- tempfile("pair test ")
stopifnot(dir.create(file.path(fixture,"data"),recursive=TRUE))
files <- c("job.R","launch.R","setup.R","engine")
stopifnot(all(file.symlink(file.path(root,files),file.path(fixture,files))))
set.seed(4750L)
Y <- matrix(rpois(108L,12),ncol=3L,dimnames=list(NULL,letters[1:3]))
g <- gls_graph(data.frame(name=letters[1:3]),matrix(1,3,3)-diag(3))
quality <- matrix(TRUE,36L,3L)
d <- list(app="divvy",name="synthetic",Y=Y,graph=g,Q=matrix(sin(1:36),36L),
          tr=2:30,te=31:36,time=as.character(1:36),quality=quality,mask=quality[31:36,])
input <- file.path(fixture,"data","synthetic.rds")
saveRDS(d,input)
plan <- transform(plan,name="synthetic",panel="synthetic",sha256=sha(input),
                  iterations=32L,retained=16L,warmup=16L,checkpoint=8L,forecasts=32L,
                  sites=3L,origins=6L,valid=18L,terms=6L,train=29L,calendar=1L)
# Replace only the design in this test process. This fixture cannot open real data.
study_plan <- function(...)plan
capacity <- study_available()
if(capacity<16L)stop("Run this synthetic concurrency check with at least 16 available cores.")
run <- function(allocation,out,cores=8L) {
  # Simulate smaller scheduler allocations while keeping --cores unchanged.
  Sys.setenv(SLURM_CPUS_PER_TASK=allocation)
  stopifnot(study_available()==allocation)
  if(!dir.exists(out))stopifnot(dir.create(out),file.symlink(normalizePath(file.path(cache,"_library")),
                                                           file.path(out,"_library")))
  study_main("run-divvy",fixture,c("--action=run",paste0("--cores=",cores),paste0("--output=",out)))
}
single <- tempfile("single ")
pair <- tempfile("pair ")
a <- run(8L,single)
b <- run(16L,pair)
stopifnot(identical(a[.study_scores],b[.study_scores]),all(b$n==18L))
receipts <- file.path(pair,"full",plan$job,"receipt.rds")
before <- tools::md5sum(receipts)
for(group in list(1:2,3:4)){
  folders <- dirname(receipts[group])
  stopifnot(max(file.mtime(file.path(folders,"fit.receipt")))<=min(file.mtime(receipts[group])))
  pids <- unlist(lapply(group,function(i){
    one <- file.path(single,"full",plan$job[i])
    two <- file.path(pair,"full",plan$job[i])
    x <- readRDS(file.path(one,"fit.rds"))
    y <- readRDS(file.path(two,"fit.rds"))
    for(j in seq_len(8L))
      stopifnot(identical(x$chains[[j]]$draw_chunks$hashes,y$chains[[j]]$draw_chunks$hashes))
    px <- read_result(plan[i,],one)$result$prediction
    py <- read_result(plan[i,],two)$result$prediction
    stopifnot(identical(px$draws,py$draws),identical(px$chunk_sha256,py$chunk_sha256))
    vapply(y$chains,"[[",0,"worker_pid")
  }))
  stopifnot(length(unique(pids))==16L)
}
stopifnot(identical(b,run(8L,pair)),identical(b,run(16L,pair)),identical(before,tools::md5sum(receipts)))
# Exercise wider scheduling on synthetic counts with only two workers per
# method, limiting actual concurrency to eight processes on a 16-core host.
for(n in c(24L,32L)){
  study_available <- function()n
  out <- tempfile("small worker limit ")
  rows <- run(n,out,2L)
  stopifnot(identical(a[.study_scores],rows[.study_scores]))
  for(i in seq_len(nrow(plan))){
    f <- readRDS(file.path(out,"full",plan$job[i],"fit.rds"))
    pids <- vapply(f$chains,"[[",0,"worker_pid")
    stopifnot(length(pids)==8L,length(unique(pids))==2L,f$max_workers==2L)
  }
}
cat("Verified automatic sampling groups, identical draws, forecasts, scores, per-method limits and restart.\n")
