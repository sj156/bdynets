sha <- function(p) unname(digest::digest(file=p,algo="sha256"))
obj_hash <- function(x) digest::digest(x,algo="sha256",serializeVersion=2)
package_sources <- function() gls_source_id(file.path(repo,"bdynets"))
verify_inputs <- function() {
  x <- read.csv("SHA256.csv")
  hashes <- unname(vapply(file.path(paper,x$source),sha,""))
  if(!identical(hashes,x$sha256)) stop("Frozen inputs differ. Inspect SHA256.csv before fitting.")
  z <- read.csv("july-selection.csv")
  stopifnot(sum(z$chosen)==1L,z$n_selected[which.min(z$July_MAE)]==636,z$n_selected[z$chosen]==636)
}
divvy_audit <- function(folder) {
  e <- new.env(parent=globalenv())
  e$commandArgs <- function(...) folder
  sys.source("audit.R",envir=e)
}
case_key <- function(job,datadir) {
  f <- c("../gls/design.R","../gls/projection.R","july-selection.csv","../gls/annual.R","../gls/analysis.R")
  obj_hash(list(schema=1L,count_model=bdynets:::.gls_launcher_model(), selection=bdynets:::.gls_launcher_selection(),job=as.list(job),scripts=vapply(f,sha,""),package=package_sources(),
    inputs=unname(vapply(file.path(datadir,c("divvy-24-od-202511-202610-workdays.zip",
                                             "october-lag-history.csv")),sha,""))))
}
atomic <- function(p,x) bdynets::bdynets_atomic_write(p,function(tmp)saveRDS(x,tmp,version=2))
csv <- function(x,p) bdynets::bdynets_atomic_write(p,function(tmp)write.csv(x,tmp,row.names=FALSE))
check_result <- function(dir,key,job) {
  meta <- readRDS(file.path(dir,"complete.rds"))
  stopifnot(identical(meta$key,key),identical(as.list(meta$job),as.list(job)),
            identical(sha(file.path(dir,"result.rds")),meta$checksum))
  result <- readRDS(file.path(dir,"result.rds"))
  stopifnot(all(c("diagnostics","chain_segments") %in% names(result)),
            nrow(result$chain_segments)==3L*job$chains)
  screened <- bdynets:::.gls_launcher_selection()=="amplitude"
  if (screened) {
    z <- result$screen
    stopifnot(is.data.frame(z),nrow(z)==636L,!anyDuplicated(z[c("target","source","lag")]),
              all(is.finite(z$exceedance_probability)),
              all(z$selected==(z$exceedance_probability > z$c_A)),is.null(result$dss_path))
  }
  if(job$window=="annual") {
    stopifnot(nrow(result$edges)==408L,nrow(result$contrasts)==7L,
              nrow(result$monthly)==48L,nrow(result$by_chain)==7L*job$chains)
    if(!screened && job$model=="dynamic-graph") stopifnot(sum(result$dss_path$chosen)==1L,
         nrow(result$dss_terms)==636L,nrow(result$dss_chain)==job$chains)
  } else {
    x <- result$forecasts
    stopifnot(nrow(x)==meta$n_test*24L,!anyDuplicated(x[c("time","route")]),
              all(x$origin<x$time),all(x$last_known<=x$origin),
              nrow(result$chain_scores)==2L*job$chains,
              isTRUE(all.equal(divvy_loss(x),result$scores[1,names(divvy_loss(x))],
                               check.attributes=FALSE,tolerance=1e-12)))
  }
  list(meta=meta,result=result)
}
# Keep the original job IDs in the scientific identity and archive metadata.
study_job_path <- function(root,job) {
  horizon <- if (job$horizon==24L) "divvy-summer-24h" else "divvy-summer"
  id <- if (job$model=="adaptive") "adaptive_gls" else "gls"
  fit_path(file.path(root,horizon),id,job$window=="annual")
}

divvy_run <- function(p,job,root,datadir,cores) {
  path <- study_job_path(root,job)
  dest <- file.path(path,"compact")
  dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  lock <- bdynets:::.gls_checkpoint_lock(file.path(path,"job.lock"))
  on.exit(filelock::unlock(lock))
  key <- case_key(job,datadir)
  message(format(Sys.time()),"  ",job$job)
  if(file.exists(file.path(dest,"complete.rds"))) {
    check_result(dest,key,job)
    message("Verified existing summary")
    return(invisible(NULL))
  }
  guard <- file.path(path,"identity.rds")
  if(file.exists(guard)) stopifnot(identical(readRDS(guard),key)) else atomic(guard,key)
  s <- divvy_spec(p,job)
  start <- Sys.time()
  fit <- divvy_fit(s,job,file.path(path,"checkpoint"),cores,sha("../gls/design.R"))
  sampled <- Sys.time()
  z <- divvy_diagnostics(fit,s)
  if (fit$control$selection=="amplitude") z$screen <- bdynets::gls_screen(fit)
  if(job$window=="annual") {
    z <- c(z,annual_summary(fit,s$pairs,s$d$times))
    if(job$model=="dynamic-graph" && fit$control$selection=="dss") z <- c(z,annual_dss(fit,s))
  } else z <- c(z,divvy_predict(fit,s,job))
  z$acceptance <- do.call(rbind,lapply(fit$chains,function(x) data.frame(chain=x$chain_id,
    coefficients=x$covariance_acceptance,shift=x$factor_shift_acceptance,affinity=x$chi_acceptance)))
  result <- file.path(dest,"result.rds")
  atomic(result,z)
  stopifnot(identical(readRDS(result),z))
  meta <- list(key=key,checksum=sha(result),job=job,runtime=capture.output(sessionInfo()),
         rng=RNGkind(),n_train=length(s$d$train),n_test=length(s$d$test),
         train=range(s$d$times[s$d$train]),n_terms=nrow(s$pairs),control=s$ctrl,
         dispatch_seconds=as.numeric(difftime(sampled,start,units="secs")),
         chain_seconds=vapply(fit$chains,function(x) if(is.null(x$elapsed)) NA_real_ else x$elapsed,0.0),
         machine=Sys.info()[c("sysname","machine")])
  atomic(file.path(dest,"complete.rds"),meta)
  check_result(dest,key,job)
  message("Verified and saved ",job$job)
  invisible(NULL)
}
