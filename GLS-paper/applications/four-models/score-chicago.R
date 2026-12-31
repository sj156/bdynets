#!/usr/bin/env Rscript
# Re-score the two completed .9017 or .9023 Chicago Poisson jobs with the same
# forecast-ensemble conventions used by .9023. No sampling or fitting.
# A single original output root, or one --input per host/portable root.
# Rscript --vanilla score-chicago.R --input=~/bdynets-chicago-9023/one-mac-8chains \
#   --output=~/chicago-poisson-scores --cores=8
# The new directory's parent must exist. Allow 2.2 GB for disposable tiles.
# Pass --profile=smoke only to verify archived smoke jobs.
args <- commandArgs(TRUE)
usage <- paste("Use --input=ORIGINAL_ROOT [--input=OTHER_ROOT] --output=NEW_DIRECTORY",
               "[--cores=1..10] [--profile=full|smoke]")
if(!length(args)) {
  cat(usage,"\n")
  quit(save="no",status=0L)
}
if(any(!grepl("^--(profile|input|output|cores)=.+$",args)))stop(usage)
arg <- function(key,default=character()) {
  x <- args[startsWith(args,paste0("--",key,"="))]
  if(length(x))sub("^--[^=]+=","",x) else default
}
inputs <- arg("input")
out <- path.expand(arg("output"))
cores <- as.numeric(arg("cores","8"))
profile <- arg("profile","full")
if(!length(inputs)%in%1:2 || length(out)!=1L || length(cores)!=1L ||
    !cores%in%1:10 || length(profile)!=1L || !profile%in%c("full","smoke"))
  stop(usage)
inputs <- unique(normalizePath(path.expand(inputs),mustWork=TRUE))
out <- file.path(normalizePath(dirname(out),mustWork=TRUE),basename(out))
if(file.exists(out)||any(startsWith(out,paste0(inputs,"/"))))
  stop("Choose a fresh output directory outside the original results.")
root <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])))
source(file.path(root,"stream.R"))
source(file.path(root,"metrics.R"))
full <- profile=="full"
panel <- if(full)"large" else "smoke"
seed <- if(full)985000L else 980000L
data_file <- file.path(root,"data",paste0(panel,".rds"))
panel_hash <- .forecast_sha(data_file)
d <- readRDS(data_file)
models <- c(gls="GLS",re="RE-GLS")
# Frozen original code and dataset fingerprints from Chicago-workstations-9017.
# Check the expected job identity in addition to the result and chunk hashes.
legacy_signatures <- if(full)
  c(gls="865814bc9de9b837fbd84947d12728de60d3bfb1b6fb2dcf439f703b6ff75c4d",
    re="e608b03658f2e3bd81fe9f5969a6a726323f0b13499c1dedcf80cc9bda1d133a") else NULL
read_legacy <- function(m) {
  job <- paste(panel,m,seed,sep="_")
  paths <- file.path(inputs,profile,job)
  from <- paths[file.exists(file.path(paths,"receipt.rds"))]
  if(length(from)!=1L)stop("Need exactly one completed ",job," in the input roots.")
  record <- readRDS(file.path(from,"config.rds"))
  receipt <- readRDS(file.path(from,"receipt.rds"))
  legacy <- identical(record$code,"fb0870e303c596b1a48056ad9e5530e31d1725310c039fed6f67d17a7971dc9c")
  # The two archived releases used ten chains. Select the expected schedule
  # from the verified source fingerprint, never from the incoming fit.
  previous <- identical(record$code,"e1f104057b9de7c6138f7587a986132692f5c7d6e7a44bacd8feeeed85f0c88c")
  current <- identical(record$code,"c8bdb08d0e00f79b986b2538ee0b8bf910a8047b01899fc0b3525329d915a7b6")
  if(!legacy && !previous && !current)stop("Unrecognized Chicago source fingerprint")
  chains <- if(!full)4L else if(current)8L else 10L
  version <- if(legacy)"9017" else "9023"
  expected <- digest::digest(paste(c(paste0("chicago-",version),record$code,profile,job,panel_hash),
                                  collapse="\n"),algo="sha256",serialize=FALSE)
  result <- file.path(from,"result.rds")
  stopifnot(identical(record$spec$sha256,panel_hash),identical(record$spec$job,job),
            identical(receipt$signature,expected),identical(record$signature,expected),
            identical(receipt$digest,.forecast_sha(result)))
  if(full && legacy)stopifnot(identical(expected,legacy_signatures[[m]]))
  z <- readRDS(result)
  x <- z$result
  p <- x$prediction
  g <- x$metadata$control
  ids <- if(full)as.integer(outer(seq.int(5L,19995L,10L),20000L*(seq_len(chains)-1L),"+")) else 1:32
  stopifnot(identical(z$signature,expected),identical(z$row,receipt$row),
       identical(g$n_chains,chains),identical(record$spec$chains,chains),
       identical(record$spec$forecasts,length(ids)),
       z$row$method==m,z$row$status%in%c("ok","warning"),z$row$profile==profile,
       z$row$app=="chicago",z$row$panel==panel,z$row$seed==seed,
       identical(z$session$otherPkgs$bdynets$Version,paste0("0.3.0.",version)),
       identical(z$mask,d$mask),identical(z$observed,d$Y[d$te,,drop=FALSE]),
       identical(z$time_labels,d$time[d$te]),identical(x$mu,p$mean),
       identical(p$draws,ids),identical(x$metadata$draws,ids),
       x$metadata$prediction_seed==seed+20000L,identical(g$matched,models[[m]]),
       identical(p$label,g$matched),g$likelihood=="poisson",g$seed==seed)
  if(full) {
    by_chain <- matrix(ids,ncol=chains)
    blocks <- lapply(0:99,function(i)as.integer(by_chain[20L*i+seq_len(20L),,drop=FALSE]))
    stopifnot(g$n_iter==23000L,g$burn_mcmc==3000L,g$thin==1L,
              length(p$chunks)==100L,identical(p$chunk_draws,blocks))
  }
  s <- mean_scores(d,x$mu)
  stopifnot(isTRUE(all.equal(unname(s),as.numeric(z$row[1,names(s)]),tolerance=1e-10)))
  list(from=from,row=z$row,prediction=p,receipt=receipt)
}

rescore <- function(m,record) {
  message("Reading archived Chicago ",models[[m]]," forecasts")
  p <- record$prediction
  # Scratch goes into the fresh output folder. The forecast files are
  # read through a temporary symlink, leaving the input roots untouched.
  link <- file.path(out,"forecast")
  if(full) {
    if(!file.symlink(file.path(record$from,"forecast"),link))
      stop("Use a local output filesystem supporting symbolic links.")
    on.exit(unlink(link))
  } else {
    stopifnot(dir.create(link))
    on.exit(unlink(link,recursive=TRUE))
    path <- .forecast_names(1L)
    saveRDS(p,file.path(out,path))
    p$chunks <- path
    p$chunk_draws <- list(p$draws)
    p$chunk_sha256 <- .forecast_sha(file.path(out,path))
  }
  p$likelihood <- "poisson"
  distribution <- posterior_scores(d,p,out,as.integer(cores))
  row <- record$row
  scores <- distribution$metrics
  if(!full)stopifnot(isTRUE(all.equal(unname(scores),as.numeric(row[1,names(scores)]),
                                     tolerance=1e-9)))
  row[names(scores)] <- as.list(scores)
  saveRDS(list(row=row,distribution=distribution,mu=p$mean,receipt=record$receipt,
               source=record$from,mask=d$mask,observed=d$Y[d$te,,drop=FALSE],
               time_labels=d$time[d$te],scorer_sha256=.forecast_sha(file.path(root,"metrics.R"))),
          file.path(out,paste0(m,".rds")))
  row
}

records <- lapply(names(models),read_legacy)
if(!identical(records[[1L]]$prediction$draws,records[[2L]]$prediction$draws))
  stop("GLS and RE-GLS must use the same chain count and forecast draw IDs.")
if(!dir.create(out))stop("Cannot create ",out)
rows <- Map(rescore,names(models),records)
write.csv(do.call(rbind,rows),file.path(out,"chicago-poisson-scores.csv"),row.names=FALSE)
cat("Chicago Poisson",profile,"scores in",out,"\n")
