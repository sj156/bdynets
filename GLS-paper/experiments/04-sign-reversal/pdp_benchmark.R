# Usage from the study directory:
# Rscript pdp_benchmark.R /path/to/pdp_native results/pilot/rep-001/rho-015 [...]
# Set PDP_VERIFY_ONLY=1 to reuse a completed C++ search and still rerun all R checks.
source_file_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(gsub("~+~", " ", source_file_arg, fixed=TRUE))), "study_io.R"))
source(file.path(dirname(normalizePath(gsub("~+~", " ", source_file_arg, fixed=TRUE))), "driver-options.R"))
args <- commandArgs(TRUE)
stopifnot(length(args) >= 2L)
exe <- normalizePath(args[1],mustWork=TRUE)
suppressPackageStartupMessages(library(glmnet))
stopifnot(as.character(packageVersion("glmnet")) == "5.2")
cases <- normalizePath(args[-1], winslash = "/", mustWork = TRUE)
roots <- unique(dirname(dirname(cases)))
if (length(roots) != 1L) stop("Supply cases from one generated study root")
archive <- file.path(roots, "provenance", "changepoints_1.1.0.tar.gz")
stopifnot(identical(study_sha256(archive),
                    "73b7e389d8d5590d91ecb369f57b80f605b3c9f231da04be54a650b9b9c593f1"))
src <- tempfile("pdp-cran-")
dir.create(src)
utils::untar(archive, files=file.path("changepoints/R",c("SEPP.R","general_functions.R")), exdir=src)
source(file.path(src,"changepoints/R/general_functions.R"))
source(file.path(src,"changepoints/R/SEPP.R"))

write_matrix <- function(x,file) write.table(x,file,sep=",",row.names=FALSE,col.names=FALSE,quote=FALSE)
read_work <- function(file,n) {
  work <- read.csv(file)
  stopifnot(tail(work$end,1) == n)
  work
}
search <- function(y,train,delta,delta2,out) {
  txt <- file.path(out,"counts.txt")
  work <- file.path(out,"native-dp-work.csv")
  write.table(y,txt,row.names=FALSE,col.names=FALSE,quote=FALSE)
  status <- system2(exe,c(shQuote(txt),shQuote(work),ncol(y),nrow(y),train,delta,delta2),
                    stderr=file.path(out,"native-search.log"))
  stopifnot(status==0)
  read_work(work,nrow(y))
}
breaks_from_work <- function(work,n) {
  rows <- work[!duplicated(work$end,fromLast=TRUE),]
  next_end <- setNames(rows$predecessor,as.character(rows$end))
  out <- integer()
  repeat {
    n <- as.integer(next_end[as.character(n)])
    stopifnot(is.finite(n),n>=0)
    if(n==0) break
    out <- c(n,out)
  }
  out
}
test_native <- function() {
  # Complete native searches on a different, fixed matrix, including both boundaries.
  set.seed(760031)
  y <- matrix(rpois(34*4,2),34,4)
  delta <- 7L
  scratch <- tempfile("pdp-exact-check-")
  dir.create(scratch)
  work <- search(y,24L,delta,35L,scratch)
  for(n in c(24L,34L)) {
    capture.output(official <- DP.SEPP(t(y[seq_len(n),]),.1,.03,delta,35,.5,6))
    stopifnot(identical(as.integer(official$cpt),breaks_from_work(work,n)))
  }
  native_cost <- vapply(seq_len(nrow(work)),function(k) {
    error.seg.SEPP(work$start[k],work$end[k],t(y),.03,delta,35,.5,6)$dist
  },numeric(1))
  discrepancy <- max(abs(native_cost-work$cost))
  if(discrepancy>1e-7) stop("Small native segment validation failed ",discrepancy)
  discrepancy
}
native_segments <- function(y,work,n,delta,delta2) {
  breaks <- breaks_from_work(work,n)
  s <- c(1L,breaks+1L)
  e <- c(breaks,n)
  fit <- lapply(seq_along(s),function(k)
    error.seg.SEPP(s[k],e[k],t(y[seq_len(n),,drop=FALSE]),.03,delta,delta2,.5,6))
  found <- match(paste(s,e),paste(work$start,work$end))
  discrepancy <- max(abs(vapply(fit,`[[`,numeric(1),"dist")-work$cost[found]))
  stopifnot(is.finite(discrepancy),discrepancy<1e-7)
  list(breaks=breaks, starts=s, ends=e, B=lapply(fit,`[[`,"transition.hat"),
       max_error=discrepancy)
}
structure_score <- function(method,fit,truth,out) {
  tau <- truth$change_response-1L
  avg <- function(a,b) {
    weights <- pmax(0,pmin(fit$ends,b)-pmax(fit$starts,a)+1L)/(b-a+1L)
    Reduce(`+`,Map(`*`,fit$B,weights))
  }
  pre <- avg(1L,tau)
  post <- avg(tau+1L,max(fit$ends))
  support <- Reduce(`|`,lapply(fit$B,function(x)x!=0))
  write_matrix(pre,file.path(out,paste0(method,"-pre.csv")))
  write_matrix(post,file.path(out,paste0(method,"-post.csv")))
  write_matrix(1L*support,file.path(out,paste0(method,"-support.csv")))
  do.call(rbind,lapply(c("cross","self"),function(group) {
    keep <- if(group=="cross") row(pre)!=col(pre) else row(pre)==col(pre)
    signal <- truth$A_pre!=0 | truth$A_post!=0
    true <- signal & keep
    tp <- sum(true & support)
    fp <- sum(keep & !signal & support)
    fn <- sum(true & !support)
    data.frame(method,group,train_length=max(fit$ends),n_changes=length(fit$breaks),
      break_after_response=paste(fit$breaks,collapse="|"),TP=tp,FP=fp,FN=fn,
      precision=if(tp+fp>0L)tp/(tp+fp) else NA_real_,recall=tp/(tp+fn),
      joint_sign_recovery=mean((support & sign(pre)==sign(truth$A_pre) & sign(post)==sign(truth$A_post))[true]),
      pre_sign_recovery=mean(sign(pre[true])==sign(truth$A_pre[true])),
      post_sign_recovery=mean(sign(post[true])==sign(truth$A_post[true])),
      raw_effect_rmse=sqrt(mean(c((pre[keep]-truth$A_pre[keep])^2,(post[keep]-truth$A_post[keep])^2))))
  }))
}
change_score <- function(method,fit,truth) {
  b <- fit$breaks
  errors <- abs(b-(truth$change_response-1L))
  data.frame(method,retrospective_length=max(fit$ends),n_changes=length(b),
    break_after_response=paste(b,collapse="|"),first_post_response=paste(b+1L,collapse="|"),
    absolute_count_error=abs(length(b)-1L),nearest_absolute_error=if(length(b))min(errors) else NA_real_,
    hausdorff=if(length(b))max(errors) else NA_real_)
}
fit_panel <- function(path,small_validation_error) {
  path <- normalizePath(path,mustWork=TRUE)
  out <- file.path(s4_methods(path),"pdp")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  p <- readRDS(file.path(path,s4_data_name()))
  y <- unname(p$Y)
  n <- nrow(y)
  train <- max(p$split$train)
  stopifnot(identical(dim(y),c(450L,30L)),identical(as.integer(p$split$train),1:300))
  delta <- 3L*ncol(y)
  delta2 <- n+1L
  if(Sys.getenv("PDP_VERIFY_ONLY")=="1") {
    stopifnot(all(as.matrix(read.table(file.path(out,"counts.txt")))==y))
    work <- read_work(file.path(out,"native-dp-work.csv"),n)
  } else work <- search(y,train,delta,delta2,out)
  trainfit <- list(native = native_segments(y, work, train, delta, delta2))
  retrofit <- list(native = native_segments(y, work, n, delta, delta2))
  # Independently check additional segment losses scattered across each full DP.
  checked <- unique(round(seq(1,nrow(work),length.out=12L)))
  differences <- vapply(checked,function(i) {
    abs(error.seg.SEPP(work$start[i],work$end[i],t(y),.03,delta,delta2,.5,6)$dist-work$cost[i])
  },numeric(1))
  stopifnot(max(differences)<1e-7)
  saveRDS(list(training=trainfit, retrospective=retrofit, minimum_spacing_delta=delta,
    maximum_spacing_delta2=delta2,native_lambda=.03,native_gamma=.1,native_intercept=.5,
    native_cap=6, panel_md5=unname(tools::md5sum(file.path(path,s4_data_name()))),
    package_version=as.character(packageVersion("glmnet")),tested_intervals=work[checked,c("start","end")],
    max_validation_error=max(small_validation_error,differences,trainfit$native$max_error,
                             retrofit$native$max_error)),file.path(out,"fit-audit.rds"))
  # Truth is read only after all training and retrospective fits have been frozen.
  truth <- readRDS(file.path(path,"truth.rds"))
  write.csv(do.call(rbind,lapply(names(trainfit),function(k) structure_score(k,trainfit[[k]],truth,out))),
            file.path(out,"training-structure.csv"),row.names=FALSE)
  write.csv(do.call(rbind,lapply(names(retrofit),function(k) change_score(k,retrofit[[k]],truth))),
            file.path(out,"retrospective-changepoints.csv"),row.names=FALSE)
  message("Verified and scored ",path)
}
validation <- test_native()
for(path in cases) fit_panel(path,validation)
