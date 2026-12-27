#!/usr/bin/env Rscript
# From the repository root: Rscript GLS-paper/applications/pems/check-launchers.R
# Supply --neural to check all competitors on CUDA or CPU.
local({
  root <- normalizePath("GLS-paper",mustWork=TRUE)
  source(file.path(root,"applications/results.R"),local=TRUE)
  parent <- tempfile("PeMS smoke ")
  dir.create(parent)
  out <- file.path(parent,"pems")
  invoke <- function(arm,action,...,fail=FALSE) {
    args <- c("--vanilla",file.path(root,"tools",paste0("pems-",arm,".R")),
              paste0("--action=",action),"--profile=smoke","--cores=2",
              paste0("--results-dir=",parent),...)
    status <- system2(file.path(R.home("bin"),"Rscript"),shQuote(args),
                      stdout=if (fail) FALSE else "",stderr=if (fail) FALSE else "")
    stopifnot((status!=0L)==fail)
  }
  # A smaller worker budget must not reduce the full study's chain count.
  full <- system2(file.path(R.home("bin"),"Rscript"),shQuote(c("--vanilla",
    file.path(root,"tools","pems-gls.R"),"--profile=full","--action=plan","--cores=4",
    paste0("--results-dir=",file.path(parent,"full")))),stdout=TRUE)
  stopifnot(is.null(attr(full,"status")),
    any(grepl("10 chains x 20000 iterations, 15000 warmup per chain, 50000 retained per model",full,fixed=TRUE)),
    any(grepl("up to 4 chain workers",full,fixed=TRUE)))
  long <- system2(file.path(R.home("bin"),"Rscript"),shQuote(c("--vanilla",
    file.path(root,"tools","pems-gls.R"),"--profile=pilot-long","--action=plan",
    paste0("--results-dir=",file.path(parent,"long")))),stdout=TRUE)
  stopifnot(is.null(attr(long,"status")),
    any(grepl("8 chains x 15000 iterations, 5000 warmup per chain, 80000 retained per model",long,fixed=TRUE)))
  invoke("competitors","plan")
  invoke("gls","data")
  invoke("gls","plan","--seed=7",fail=TRUE)
  invoke("gls","plan","--cores=3",fail=TRUE)
  d <- readRDS(file.path(out,"data.rds"))
  extended <- readRDS(file.path(parent,"long","pems","data.rds"))
  stopifnot(identical(extended$workday,d$workday),identical(extended$history,d$history),
            identical(extended$benchmark,d$benchmark))
  stopifnot(!"recent" %in% names(d$benchmark),nrow(d$workday$pairs)==62L)
  # Independent date-based recomputation for every test slot, including the
  # weekend gap. Changing later observations must not enter today's predictor.
  x <- d$workday
  days <- substr(x$time_labels,1,10)
  slots <- substr(x$time_labels,12,19)
  for (i in x$split$test) {
    prior <- tail(which(days<days[i] & slots==slots[i]),5L)
    stopifnot(length(prior)==5L,
      max(abs(log1p(colMeans(x$Y[prior,]))-d$history$center-d$history$recent[i,]))<1e-10)
  }
  invoke("gls","run")
  fit <- readRDS(file.path(job_path(out,"adaptive_gls"),"fit.rds"))
  prior <- bdynets:::.gls_launcher_prior()
  diag <- read.csv(file.path(job_path(out,"adaptive_gls"),"diagnostics.csv"))
  stopifnot(identical(fit$control$nb_size_prior,prior),
            identical(readRDS(file.path(job_path(out,"gls"),"fit.rds"))$control$nb_size_prior,prior),
            sum(diag$parameter=="nb_size")==as.integer(!is.null(prior)))
  if (!is.null(prior)) {
    sizes <- bdynets::gls_read_general_draws(fit,"nb_size")$nb_size
    stopifnot(length(sizes)==36L,all(is.finite(sizes)),all(sizes>0),sd(sizes)>0,
              abs(diag$mean[diag$parameter=="nb_size"]-mean(sizes))<1e-8)
  }
  stopifnot(fit$control$factor_shift,fit$control$local_scale_transport,
            fit$control$discount_update=="collapsed",
            fit$control$global_scale_transport,fit$control$global_scale_interweave,
            all(vapply(fit$chains,function(ch)
              all(ch$coefficient_trace$proposed==12L),logical(1))))
  rates <- read.csv(file.path(job_path(out,"adaptive_gls"),"acceptance.csv"))
  stopifnot(nrow(rates)==3L,all(rates$joint>0 & rates$joint<=1),
            all(rates$detector>0 & rates$detector<=1))
  for (model in c("gls","adaptive_gls"))
    stopifnot(readRDS(file.path(job_path(out,model),"fit.rds"))$control$n_chains==3L)
  invoke("gls","run","--model=adaptive_gls")
  neural <- "--neural" %in% commandArgs(TRUE)
  if (neural) {
    invoke("competitors","run")
    comparison <- read.csv(file.path(out,"competitors","scores.csv"))
    stopifnot(nrow(comparison)==5L,all(comparison$cells==3455L),
              all(comparison$coverage95>=0 & comparison$coverage95<=1))
    for (job in c("gwn","stgcn")) {
      meta <- readRDS(file.path(job_path(out,job),"training.rds"))
      stopifnot(meta$device %in% c("cpu","cuda"),meta$valid_test_cells==3455L)
    }
    invoke("competitors","run")
  }
  invoke("gls","report")
  stopifnot(identical(rates,read.csv(file.path(out,"reports","acceptance.csv"))))
  s <- read.csv(file.path(out,"reports","comparison95.csv"))
  stopifnot(nrow(s)==if(neural) 7L else 2L, all(s$Cells==3455L),
            all(is.finite(s$RMSE)),all(is.finite(s$NLPD)),
            any(s$Method=="Adaptive GLS (5wd)"))
  message("PeMS smoke checks passed.")
})
