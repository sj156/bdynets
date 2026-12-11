# Fit the original Chicago log-PNAR benchmarks and the pooled history sensitivity.
# Use the common run.sh launcher, or Rscript competitors.R --data=APP --out=DIR.
script_arg <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
script_file <- normalizePath(gsub("~+~"," ",script_arg,fixed=TRUE))
arguments <- commandArgs(trailingOnly=TRUE)
if (any(!grepl("^--(out|data|archive)=.+", arguments))) stop("Expected --data=, --out= or --archive=")
keys <- sub("^--([^=]+)=.*", "\\1", arguments)
stopifnot(!anyDuplicated(keys))
options <- c(data=Sys.getenv("CHICAGO_DATA_DIR", dirname(dirname(script_file))),
             out=file.path(Sys.getenv("CHICAGO_OUTPUT_DIR", file.path(dirname(script_file),"results")), "pnar"),
             archive=Sys.getenv("CHICAGO_PNAR_ARCHIVE"))
options[keys] <- sub("^--[^=]+=", "", arguments)
data_dir <- options[["data"]]
if (dir.exists(file.path(data_dir, "data/full"))) data_dir <- file.path(data_dir,"data/full")

rate_forecast <- function(eta, observed) {
  dimnames(observed) <- dimnames(eta)
  mean <- exp(eta)
  # Retain the log intensity when a sparse individual GLM predicts below machine range.
  list(mean=mean, lower=qpois(.025,mean), upper=qpois(.975,mean),
       logprob=observed*eta - mean - lgamma(observed+1))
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
    if (!identical(old$config,fingerprint) || !identical(unname(old$checksums),checks))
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
  diagnostics <- list()
  model_fits <- list()
  archive_info <- list()
  make_design <- function(block,case) {
    design <- cbind(calendar,self1=lag1[,block],neighbor1=nbr1[,block])
    if (case$order==2) design <- cbind(design,self2=lag2[,block],neighbor2=nbr2[,block])
    if (case$family=="history") design <- cbind(design,recent=history[,block])
    design
  }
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
  annual <- function(fc,observed,model,period) {
    err <- fc$mean-observed
    scale <- max(abs(err))
    data.frame(model=model,year=period,RMSE=if(scale==0) 0 else scale*sqrt(mean((err/scale)^2)),
               MAE=mean(abs(err)),NLPD=-mean(fc$logprob),cells=length(observed),
               total=sum(fc$mean),actual=sum(observed),coverage=mean(observed>=fc$lower & observed<=fc$upper))
  }
  predict_case <- function(i,which_rows) {
    case <- candidates[i,]
    eta <- vapply(seq_along(ids),function(j) {
      design <- make_design(j,case)
      parameters <- model_fits[[case$model]][[if(case$pooled) 1L else j]]
      drop(design[which_rows,,drop=FALSE] %*% parameters)
    },numeric(length(which_rows)))
    dimnames(eta) <- list(as.character(dates[rows[which_rows]]),ids)
    fc <- rate_forecast(eta,obs[which_rows,,drop=FALSE])
    stopifnot(all(vapply(fc,function(x) all(is.finite(x)) && identical(dimnames(x),dimnames(eta)),logical(1))))
    fc
  }
  fit_case <- function(i) {
    case <- candidates[i,]
    designs <- lapply(seq_along(ids), function(j) make_design(j,case)[train,,drop=FALSE])
    if(case$pooled){
      X <- do.call(rbind,designs)
      y <- c(obs[train,])
      # A supplied historic fit is reusable after training-score, design and prediction checks.
      old_path <- file.path(options[["archive"]],paste0("crime552-PNAR",case$order,"-pooled.rds"))
      if(case$family=="standard" && nzchar(options[["archive"]]) && file.exists(old_path)) {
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
        archive_info[[case$model]] <<- list(file=old_path,md5=unname(tools::md5sum(old_path)),max_score=score)
      } else co <- fit_one(X,y,case$model,"pooled")
      list(co)
    } else lapply(seq_along(ids),function(j) fit_one(designs[[j]],obs[train,j],case$model,ids[j]))
  }
  valid <- list()
  scores <- list()
  for (i in seq_len(nrow(candidates))) {
    model <- candidates$model[i]
    tryCatch({
      model_fits[[model]] <- fit_case(i)
      valid[[model]] <- predict_case(i,validation)
      scores[[model]] <- annual(valid[[model]],obs[validation,],model,2014L)
      candidates$status[i] <- "eligible"
    },error=function(e) {
      candidates$status[i] <<- "failed-validation"
      candidates$reason[i] <<- conditionMessage(e)
    })
  }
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
  for (i in which(candidates$status=="eligible")) {
    model <- candidates$model[i]
    test_forecast <- predict_case(i,test)
    forecasts[[model]] <- Map(rbind,valid[[model]],test_forecast)
    forecasts[[model]]$coefficients <- model_fits[[model]]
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
  manifest <- list(config=fingerprint,checksums=setNames(unname(tools::md5sum(file.path(stage,checked))),checked),
                   archive=archive_info,dates=dates[rows],blocks=ids,train=train,validation=validation,test=test,
                   selection="Validation only; primary RMSE; secondary NLPD; lexical method name breaks ties")
  saveRDS(manifest,file.path(stage,"manifest.rds"))
  stopifnot(file.rename(stage,destination))
  print(candidates,row.names=FALSE)
  print(selection,row.names=FALSE,digits=7)
}
run()
