#!/usr/bin/env Rscript
# Check the summer split, output shapes, publication and restart with simulated counts.
root <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])))
source(file.path(root,"launch.R"))
source(file.path(root,"competitors.R"))
source(file.path(root,"metrics.R"))
source(file.path(root,"job.R"))
study_threads()
args <- commandArgs(TRUE)
if (length(args)>1L || (length(args) && !args%in%c("counts","neural")))
  stop("Usage: verify-divvy-controls.R [counts|neural]")
mode <- if(length(args))args[1L] else "counts"
a <- study_plan(root,"run-divvy","smoke",methods=mode)
competitor_check(root,a$method)
# Simulate new outcomes and histories. Keep the real grid and graph to check the split.
d <- readRDS(file.path(root,"data","divvy.rds"))
k <- ncol(d$Y)
set.seed(9217L)
tt <- as.numeric(as.POSIXct(d$time,tz="UTC"))
idx <- as.integer((tt-min(tt))/10800)+57L
raw <- matrix(rpois(max(idx)*k,10),max(idx),k,dimnames=list(NULL,colnames(d$Y)))
d$Y <- raw[idx,]
for (h in names(d$lag_counts))d$lag_counts[[h]] <- raw[idx-as.integer(h),]
d$seasonal <- Reduce("+",lapply(1:5,function(j)d$Y[d$te-8L*j,,drop=FALSE]))/5
d$pre <- raw[56,,drop=FALSE]
data <- tempfile("synthetic-summer-")
stopifnot(dir.create(data))
input <- file.path(data,"divvy.rds")
saveRDS(d,input)
a$sha256 <- sha(input)
action <- "run"
profile <- "smoke"
cores <- 4L
for(i in seq_len(nrow(a))){
  folder <- tempfile("fixture-")
  r <- run_one(a[i,],folder)
  meta <- read_result(a[i,],folder)$result$metadata
  if(r$method%in%c("pnar","lasso","ridge"))stopifnot(identical(meta$validation_rows, c(249L,344L)),meta$validation_n==96*24)
  if(r$method%in%study_neural)stopifnot(meta$nvalidation==96L,meta$ntrain==344L)
  stopifnot(r$n==4032L,r$origins==168L,is.finite(r$RMSE),identical(run_one(a[i,],folder),r))
  cat(r$method,"synthetic ok\n")
}
