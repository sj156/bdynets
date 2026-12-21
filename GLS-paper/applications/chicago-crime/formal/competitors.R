# Fit the original Chicago log-PNAR benchmarks and the pooled history sensitivity.
# Use the common run.sh launcher, or Rscript competitors.R --data=APP --out=DIR [--cores=N].
script_arg <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
script_file <- normalizePath(gsub("~+~"," ",script_arg,fixed=TRUE))
arguments <- commandArgs(trailingOnly=TRUE)
if (any(!grepl("^--(out|data|archive|cores)=.+", arguments))) stop("Expected --data=, --out=, --archive= or --cores=")
keys <- sub("^--([^=]+)=.*", "\\1", arguments)
stopifnot(!anyDuplicated(keys))
options <- c(data=Sys.getenv("CHICAGO_DATA_DIR", dirname(dirname(script_file))),
             out=file.path(Sys.getenv("CHICAGO_OUTPUT_DIR", file.path(dirname(script_file),"results")), "competitors", "pnar"),
             archive=Sys.getenv("CHICAGO_PNAR_ARCHIVE"), cores="1")
options[keys] <- sub("^--[^=]+=", "", arguments)
cores <- suppressWarnings(as.numeric(options[["cores"]]))
if (!is.finite(cores) || cores < 1 || cores != floor(cores) || cores > .Machine$integer.max)
  stop("--cores must be a positive integer.", call.=FALSE)
cores <- as.integer(cores)
# BLAS reads its thread environment at process startup on some platforms.
limits <- c(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
            VECLIB_MAXIMUM_THREADS="1", BLIS_NUM_THREADS="1")
if (any(Sys.getenv(names(limits)) != limits)) {
  do.call(Sys.setenv, as.list(limits))
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  quit(status=system2(rscript, shQuote(c("--vanilla",script_file,arguments))))
}
data_dir <- options[["data"]]
if (dir.exists(file.path(data_dir, "data/full"))) data_dir <- file.path(data_dir,"data/full")

rate_forecast <- function(eta, observed) {
  dimnames(observed) <- dimnames(eta)
  mean <- exp(eta)
  # Retain the log intensity when a sparse individual GLM predicts below machine range.
  list(mean=mean, lower=qpois(.025,mean), upper=qpois(.975,mean),
       logprob=observed*eta - mean - lgamma(observed+1))
}

make_design <- function(block,case,panel) {
  design <- cbind(panel$calendar,self1=panel$lag1[,block],neighbor1=panel$nbr1[,block])
  if (case$order==2) design <- cbind(design,self2=panel$lag2[,block],neighbor2=panel$nbr2[,block])
  if (case$family=="history") design <- cbind(design,recent=panel$history[,block])
  design
}

annual <- function(fc,observed,model,period) {
  err <- fc$mean-observed
  scale <- max(abs(err))
  data.frame(model=model,year=period,RMSE=if(scale==0) 0 else scale*sqrt(mean((err/scale)^2)),
             MAE=mean(abs(err)),NLPD=-mean(fc$logprob),cells=length(observed),
             total=sum(fc$mean),actual=sum(observed),coverage=mean(observed>=fc$lower & observed<=fc$upper))
}

predict_case <- function(case,coefficients,which_rows,panel) {
  eta <- vapply(seq_along(panel$ids),function(j) {
    design <- make_design(j,case,panel)
    parameters <- coefficients[[if(case$pooled) 1L else j]]
    drop(design[which_rows,,drop=FALSE] %*% parameters)
  },numeric(length(which_rows)))
  dimnames(eta) <- list(as.character(panel$dates[which_rows]),panel$ids)
  fc <- rate_forecast(eta,panel$obs[which_rows,,drop=FALSE])
  stopifnot(all(vapply(fc,function(x) all(is.finite(x)) && identical(dimnames(x),dimnames(eta)),logical(1))))
  fc
}

# Worker functions have the global environment as their enclosure. The parent
# sends the immutable panel once to each socket, and subsequently only sends job inputs.
fit_validation_case <- function(case, panel=worker_panel) {
  started <- proc.time()[["elapsed"]]
  diagnostics <- list()
  archive_info <- NULL
  ids <- panel$ids
  train <- panel$train
  validation <- panel$validation
  obs <- panel$obs
  fit_one <- function(X,y,model,block) {
    warnings <- character()
    fit <- withCallingHandlers(stats::glm.fit(X,y,family=stats::poisson(),control=glm.control(maxit=200L)),
       warning=function(w){warnings <<- c(warnings,conditionMessage(w)); invokeRestart("muffleWarning")})
    coef <- fit$coefficients
    aliased <- is.na(coef)
    coef[aliased] <- 0  # Matches the package treatment of aliased columns.
    min_rate <- min(fit$fitted.values)
    diagnostics[[length(diagnostics)+1L]] <<- data.frame(model=model,block=block,
      converged=fit$converged,iterations=fit$iter,rank=fit$rank,aliased=sum(aliased),
      max_abs_coefficient=max(abs(coef)),min_training_rate=min_rate,warnings=paste(unique(warnings),collapse=" | "))
    if (!fit$converged || any(!is.finite(coef))) stop("Poisson regression failed for ",block)
    coef
  }
  fit_case <- function() {
    designs <- lapply(seq_along(ids), function(j) make_design(j,case,panel)[train,,drop=FALSE])
    if(case$pooled){
      X <- do.call(rbind,designs)
      y <- c(obs[train,])
      # A supplied historic fit is reusable after training-score, design and prediction checks.
      old_path <- file.path(panel$archive,paste0("crime552-PNAR",case$order,"-pooled.rds"))
      if(case$family=="standard" && nzchar(panel$archive) && file.exists(old_path)) {
        old <- readRDS(old_path)
        co <- old$coefficients[[1]]
        stopifnot(length(old$coefficients)==length(ids),all(vapply(old$coefficients,identical,logical(1),y=co)),
                  length(co)==ncol(X), all(is.finite(co)),qr(X)$rank==ncol(X))
        fitted <- exp(X%*%co)
        # Full-rank Poisson GLM is concave. Verify the score at the archived solution.
        score <- max(abs(crossprod(X,y-fitted)))/length(y)
        stopifnot(score<1e-8)
        diagnostics[[length(diagnostics)+1L]] <<- data.frame(model=case$model,block="pooled",
            converged=TRUE,iterations=NA_integer_,rank=ncol(X),aliased=0L,max_abs_coefficient=max(abs(co)),
            min_training_rate=min(fitted),warnings="")
        archive_info <<- list(file=old_path,md5=unname(tools::md5sum(old_path)),max_score=score)
      } else co <- fit_one(X,y,case$model,"pooled")
      list(co)
    } else lapply(seq_along(ids),function(j) fit_one(designs[[j]],obs[train,j],case$model,ids[j]))
  }
  result <- tryCatch({
    coefficients <- fit_case()
    forecast <- predict_case(case,coefficients,validation,panel)
    list(status="eligible",reason="",coefficients=coefficients,forecast=forecast,
         score=annual(forecast,obs[validation,,drop=FALSE],case$model,2014L))
  }, error=function(e) list(status="failed-validation",reason=conditionMessage(e)))
  result$diagnostics <- diagnostics
  result$archive <- archive_info
  result$pid <- Sys.getpid()
  result$elapsed <- unname(proc.time()[["elapsed"]] - started)
  result
}

predict_test_case <- function(job, panel=worker_panel) {
  started <- proc.time()[["elapsed"]]
  fc <- predict_case(job$case,job$coefficients,panel$test,panel)
  list(forecast=fc,pid=Sys.getpid(),elapsed=unname(proc.time()[["elapsed"]] - started))
}

run <- function() {
  files <- file.path(data_dir,c("counts_monthly.csv","adjacency_binary.csv","weights_row_normalized.csv"))
  stopifnot(all(file.exists(files)))
  fingerprint <- list(code=unname(tools::md5sum(script_file)), inputs=setNames(unname(tools::md5sum(files)),basename(files)),
                      R=as.character(getRversion()), iterations=200L)
  destination <- options[["out"]]
  dir.create(dirname(destination), recursive=TRUE, showWarnings=FALSE)
  if (dir.exists(destination)) {
    old <- readRDS(file.path(destination,"manifest.rds"))
    checks <- unname(tools::md5sum(file.path(destination,names(old$checksums))))
    # The committed serial implementation at 545f6fb has the same six
    # likelihoods, candidate order, split, and score calculations. Compare
    # every other scientific input and all five published artifact checksums.
    serial_fingerprint <- fingerprint
    serial_fingerprint$code <- "e94697f0ac5fe1bcab918e358981c1ba"
    same_config <- identical(old$config,fingerprint) || identical(old$config,serial_fingerprint)
    required <- c("candidates.csv","fit-diagnostics.csv","forecasts.rds","scores.csv","selection.csv")
    if (!same_config || !identical(names(old$checksums),required) ||
        anyNA(checks) || !identical(unname(old$checksums),checks))
      stop("Existing PNAR results differ from the requested design or their recorded checksums: ",destination)
    message("Verified and reused PNAR results in ",destination)
    return(invisible(NULL))
  }
  stage <- tempfile("pnar-staging-",tmpdir=dirname(destination))
  stopifnot(dir.create(stage))
  on.exit(unlink(stage,recursive=TRUE),add=TRUE)
  table <- read.csv(files[1],check.names=FALSE)
  counts <- as.matrix(table[,-(1:2)])
  adjacency <- as.matrix(read.csv(files[2],row.names=1,check.names=FALSE))
  published_weights <- as.matrix(read.csv(files[3],row.names=1,check.names=FALSE))
  ids <- colnames(counts)
  dates <- as.Date(table$date)
  stopifnot(identical(dim(counts),c(72L,552L)), identical(ids,rownames(adjacency)),
            identical(ids,colnames(adjacency)),identical(dimnames(adjacency),dimnames(published_weights)),
            all(counts>=0 & counts==floor(counts)),all(adjacency==t(adjacency)),all(adjacency%in%0:1),
            all(diag(adjacency)==0),all(rowSums(adjacency)>0),all(dates==seq(as.Date("2010-01-01"),by="month",length.out=72)))
  weights <- adjacency/rowSums(adjacency)
  stopifnot(max(abs(weights-published_weights))<1e-12)
  rows <- 13:72
  train <- 1:36
  validation <- 37:48
  test <- 49:60
  obs <- counts[rows,,drop=FALSE]
  calendar <- cbind(intercept=1,trend=(rows-30)/18,sin12=sin(2*pi*rows/12),cos12=cos(2*pi*rows/12))
  lag1 <- log1p(counts[rows-1,]); nbr1 <- lag1 %*% t(weights)
  lag2 <- log1p(counts[rows-2,]); nbr2 <- lag2 %*% t(weights)
  history <- log1p(t(vapply(rows,function(t) colMeans(counts[(t-12):(t-1),,drop=FALSE]),numeric(length(ids)))))
  history <- history - mean(history[train,])
  candidates <- data.frame(model=c("PNAR1-pooled","PNAR2-pooled","PNAR1-individual","PNAR2-individual",
                                  "PNAR1-pooled-history","PNAR2-pooled-history"),
                           family=rep(c("standard","history"),c(4,2)),order=rep(1:2,3),
                           pooled=rep(c(TRUE,FALSE,TRUE),each=2),status="pending",reason="")
  workers <- min(cores,nrow(candidates))
  cases <- lapply(seq_len(nrow(candidates)), function(i) candidates[i,,drop=FALSE])
  worker_panel <- list(ids=ids,dates=dates[rows],obs=obs,calendar=calendar,
                       lag1=lag1,nbr1=nbr1,lag2=lag2,nbr2=nbr2,history=history,
                       train=train,validation=validation,test=test,archive=options[["archive"]])
  pool <- NULL
  if (workers > 1L) {
    pool <- parallel::makePSOCKcluster(workers, rscript_args="--vanilla")
    on.exit(parallel::stopCluster(pool), add=TRUE)
    parallel::clusterExport(pool,c("worker_panel","make_design","predict_case","rate_forecast","annual"),
                            envir=environment())
  }
  dispatch <- function(jobs,fun) {
    if (is.null(pool)) lapply(jobs,fun,panel=worker_panel)
    else parallel::clusterApplyLB(pool,jobs,fun)
  }

  fitted <- dispatch(cases,fit_validation_case)
  names(fitted) <- candidates$model
  candidates$status <- vapply(fitted, `[[`, character(1),"status")
  candidates$reason <- vapply(fitted, `[[`, character(1),"reason")
  eligible <- which(candidates$status=="eligible")
  scores <- lapply(fitted[eligible], `[[`, "score")
  diagnostics <- unlist(lapply(unname(fitted), `[[`, "diagnostics"), recursive=FALSE)
  archive_info <- Filter(Negate(is.null),lapply(fitted, `[[`, "archive"))
  execution <- list(requested_cores=cores,workers=workers,controller_pid=Sys.getpid(),
                    jobs=data.frame(model=candidates$model, pid=vapply(fitted,`[[`,integer(1),"pid"),
                        elapsed_seconds=vapply(fitted,`[[`,numeric(1),"elapsed"),
                        test_pid=NA_integer_,test_elapsed_seconds=NA_real_,row.names=NULL))
  validation_scores <- do.call(rbind,scores)
  if(is.null(validation_scores)) stop("All PNAR validation forecasts failed")
  select <- function(family,criterion) {
    pool <- candidates$model[candidates$family==family & candidates$status=="eligible"]
    z <- validation_scores[match(pool,validation_scores$model),]
    if(!nrow(z)) stop("No eligible validation candidates in family ", family)
    best <- order(z[[criterion]],z$model)[1]
    data.frame(family=family,criterion=criterion,model=z$model[best],validation_value=z[[criterion]][best])
  }
  # Complete selection before generating a single test-year forecast.
  selection <- do.call(rbind,lapply(c("standard","history"),function(family)
     do.call(rbind,lapply(c("RMSE","NLPD"),function(criterion) select(family,criterion)))))
  write.csv(selection,file.path(stage,"selection.csv"),row.names=FALSE)
  forecasts <- list()
  # Only now send the evaluation jobs. Return results in candidate order,
  # regardless of which worker finishes first.
  test_jobs <- lapply(eligible,function(i) list(case=cases[[i]],coefficients=fitted[[i]]$coefficients))
  test_results <- dispatch(test_jobs,predict_test_case)
  names(test_results) <- candidates$model[eligible]
  for (i in eligible) {
    model <- candidates$model[i]
    test_forecast <- test_results[[model]]$forecast
    execution$jobs$test_pid[i] <- test_results[[model]]$pid
    execution$jobs$test_elapsed_seconds[i] <- test_results[[model]]$elapsed
    forecasts[[model]] <- Map(rbind,fitted[[model]]$forecast,test_forecast)
    forecasts[[model]]$coefficients <- fitted[[model]]$coefficients
    scores[[paste0(model,"-test")]] <- annual(test_forecast,obs[test,],model,2015L)
    if(!is.null(archive_info[[model]])){
      old <- readRDS(archive_info[[model]]$file)
      errors <- vapply(c("mean","lower","upper","logprob"),function(key)
        max(abs(forecasts[[model]][[key]]-old[[key]])),numeric(1))
      stopifnot(max(errors)<1e-8)
      archive_info[[model]]$max_forecast_difference <- errors
    }
    candidates$status[i] <- "complete"
  }
  scores <- do.call(rbind,scores)
  write.csv(do.call(rbind,diagnostics),file.path(stage,"fit-diagnostics.csv"),row.names=FALSE)
  write.csv(candidates,file.path(stage,"candidates.csv"),row.names=FALSE)
  write.csv(scores,file.path(stage,"scores.csv"),row.names=FALSE)
  saveRDS(forecasts,file.path(stage,"forecasts.rds"))
  checked <- sort(list.files(stage))
  manifest <- list(config=fingerprint,execution=execution,checksums=setNames(unname(tools::md5sum(file.path(stage,checked))),checked),
                   archive=archive_info,dates=dates[rows],blocks=ids,train=train,validation=validation,test=test,
                   selection="Validation only; primary RMSE; secondary NLPD; lexical method name breaks ties")
  saveRDS(manifest,file.path(stage,"manifest.rds"))
  stopifnot(file.rename(stage,destination))
  print(candidates,row.names=FALSE)
  print(selection,row.names=FALSE,digits=7)
}
run()
