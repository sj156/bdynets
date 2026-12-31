#!/usr/bin/env Rscript
# Plan checks plus a tiny synthetic test, never a real application fit.
script <- normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L]))
root <- dirname(script)
args <- commandArgs(TRUE)
source(file.path(root,"launch.R"))
if(any(Sys.getenv(study_thread_vars)!="1")){
  if(Sys.getenv("FOUR_VERIFY")=="yes")stop("Could not set single-thread limits.")
  study_threads()
  Sys.setenv(FOUR_VERIFY="yes")
  rc <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(script),shQuote(args)))
  quit(save="no",status=rc)
}
for(file in c("competitors.R","setup.R","diagnostics.R","metrics.R","stream.R","job.R"))
  source(file.path(root,file))
plans <- lapply(study_hosts,function(h)study_plan(root,h,methods=if(h=="run-divvy")study_bayes else "default"))
all_rows <- do.call(rbind,plans)
stopifnot(identical(vapply(plans,nrow,1L),c(4L,4L,2L)),!anyDuplicated(all_rows$job),
          all(all_rows$chains==8L & all_rows$iterations==23000L & all_rows$warmup==3000L),
          all(all_rows$retained==20000L & all_rows$thin==1L & all_rows$forecasts==16000L),
          all(all_rows$checkpoint==100L),identical(plans[[3L]]$method,c("nb-gls","nb-re")),
          identical(plans[[1L]]$method,study_bayes),all(plans[[1L]]$valid==4032L),all(plans[[2L]]$valid==51544))
divvy <- study_plan(root,"run-divvy",methods="all")
stopifnot(identical(divvy,study_plan(root,"run-divvy")),nrow(divvy)==32L,all(divvy$panel=="divvy"),all(divvy$train==344L),
          all(divvy$origins==168L),all(divvy$valid==4032L),
          all(table(divvy$method)[study_neural]==3L))
for(plan in plans){
  stopifnot(all(lengths(study_batches(plan,8L))==1L),
            all(lengths(study_batches(plan,16L))==2L))
}
stopifnot(identical(lengths(study_batches(divvy,16L)),c(2L,2L,rep(1L,28L))),
          identical(lengths(study_batches(divvy[2:5,],16L)),c(2L,1L,1L)))
# The per-method worker request is independent of the machine allocation.
limits <- c(1L,4L,8L,12L,15L,16L,20L,24L,32L,48L)
widths <- list(rep(1L,4L),rep(1L,4L),rep(1L,4L),rep(1L,4L),rep(1L,4L),
               c(2L,2L),rep(1L,4L),c(3L,1L),4L,4L)
for(i in seq_along(limits)){
  groups <- study_batches(plans[[1L]],limits[i])
  stopifnot(identical(lengths(groups),widths[[i]]),identical(unlist(groups),1:4))
}
stopifnot(identical(lengths(study_batches(divvy,32L)),c(4L,rep(1L,28L))),
          identical(lengths(study_batches(plans[[3]],32L)),2L))
for(key in c("winter","may","sep"))
  stopifnot(inherits(try(study_plan(root,"run-divvy",panels=key),silent=TRUE),"try-error"))
for(i in seq_len(nrow(all_rows))){
  ids <- matrix(study_forecast_ids(all_rows[i,]),ncol=8L)
  stopifnot(all(sweep(ids,2,0:7*20000,"-")==seq(5,19995,by=10)))
}
for(h in study_hosts)for(p in c("smoke","full")){
  a <- study_plan(root,h,p,methods="all")
  stopifnot(!anyDuplicated(a$job),all(a$method%in%c(study_bayes,study_refs,study_neural,
    count_methods(list(lags="1/2/3/4/8/56")))))
}
cat("Full plans, masks, lag alignment and forecast indices verified.\n")
if(identical(args,"--plan-only"))quit(save="no")
if(length(args)>1L)stop("Supply a private cache directory or --plan-only.")
cache <- if(length(args))path.expand(args[1L]) else tempdir()
ensure_study_library(root,cache)
for(i in seq_len(nrow(all_rows))){
  a <- all_rows[i,]
  cfg <- model_control(a)
  stopifnot(identical(cfg$matched,if(a$method%in%c("re","nb-re"))"RE-GLS" else "GLS"),
            identical(cfg$likelihood,if(startsWith(a$method,"nb-"))"nb" else "poisson"),
            is.null(cfg$re_ar),is.null(cfg$common_shrinkage),isTRUE(cfg$dynamic_shrinkage)==(a$app!="chicago"),
            identical(cfg$innovation_reference,if(a$app!="chicago").95 else NULL))
}
set.seed(4750L)
Y <- matrix(rpois(108L,12),ncol=3L,dimnames=list(NULL,letters[1:3]))
g <- gls_graph(data.frame(name=letters[1:3]),matrix(1,3,3)-diag(3))
Q <- matrix(sin(1:36),36L)
quality <- matrix(TRUE,36L,3L)
quality[34,3] <- FALSE
d <- list(app="divvy",name="synthetic",Y=Y,graph=g,Q=Q,tr=2:30,te=31:36,
          time=as.character(1:36),quality=quality,mask=quality[31:36,])
data <- tempfile("synthetic data ")
stopifnot(dir.create(data))
input <- file.path(data,"synthetic.rds")
saveRDS(d,input)
action <- "run"
profile <- "smoke"
cores <- 8L
for(i in seq_len(4L)){
  a <- plans[[1]][i,]
  a$name <- a$panel <- "synthetic"
  a$sha256 <- sha(input)
  a$profile <- profile
  a$iterations <- 32L
  a$retained <- a$warmup <- 16L
  a$forecasts <- 32L
  a$checkpoint <- 8L
  folder <- tempfile("tiny job ")
  row <- run_one(a,folder)
  obj <- read_result(a,folder)$result
  p <- obj$prediction
  f <- readRDS(file.path(folder,"fit.rds"))
  workers <- length(unique(vapply(f$chains,"[[",0,"worker_pid")))
  stopifnot(workers==bdynets:::.agls_worker_count(8L,8L),length(f$chains)==8L,
            nrow(obj$distribution$totals)==6L,all(is.finite(obj$distribution$metrics)),
            row$n==17L,identical(row,run_one(a,folder)),all(lengths(p$chunk_draws)==16L))
  ref <- predict(f,rows=d$te,draws=p$draws,seed=a$seed+20000L,max_workers=1L,rate_moments=TRUE)
  stopifnot(isTRUE(all.equal(p$mean,ref$mean,tolerance=1e-10)),
            isTRUE(all.equal(p$rate_moments$max_share,ref$rate_moments$max_share,tolerance=1e-10)))
  for(k in seq_along(p$chunks)){
    z <- readRDS(file.path(folder,p$chunks[k]))
    j <- match(z$draws,ref$draws)
    stopifnot(all(z$y==ref$y[,,j]),identical(z$lambda,ref$lambda[,,j]),
              identical(z$nb_size,ref$nb_size[j]))
  }
  mu <- matrix(ref$lambda,nrow=length(d$mask))[d$mask,,drop=FALSE]
  obs <- d$Y[d$te,][d$mask]
  mass <- if(is.null(ref$nb_size))dpois(obs,mu) else dnbinom(obs,size=rep(ref$nb_size,each=length(obs)),mu=mu)
  stopifnot(abs(-mean(log(rowMeans(matrix(mass,length(obs)))))-row$NLPD)<1e-10,
            identical(p,predict_study(f,d,p$draws,a$seed+20000L,1L,folder,block_limit=2L)))
  cat("fixture",file=file.path(folder,p$chunks[1]),append=TRUE)
  stopifnot(inherits(try(read_result(a,folder),silent=TRUE),"try-error"))
  cat("Synthetic",a$method,"verified with",workers,"sampler processes.\n")
}
