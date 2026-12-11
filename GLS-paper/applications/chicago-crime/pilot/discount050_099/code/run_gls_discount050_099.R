root <- "D:/research/work/BDCN/divvy simulation"
out <- file.path(root,"results/gls_lags_1_3_12_chi5_discount050_099_20261211")
parent <- file.path(root,"results/gls_lags_1_3_12_chi5_20261211")
args <- commandArgs(TRUE);action <- args[1]
if(action=="prepare") {
  stopifnot(!dir.exists(out));dir.create(out);dir.create(file.path(out,"code"));dir.create(file.path(out,"figures"))
  stopifnot(file.copy(file.path(parent,"library"),out,recursive=TRUE))
}
.libPaths(c(file.path(out,"library"),file.path(root,c(".R-library-bdynets",
  "runtime/study2-graph-laplace-20261201/library","runtime/R-library-posterior-20261114",
  "runtime/study4-four-metrics-20261204/library",".R-library-tests")),.libPaths()))
Sys.setenv(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
library(bdynets);stopifnot(packageVersion("bdynets")=="0.3.0.9004")
Sys.setenv(R_LIBS=paste(.libPaths(),collapse=.Platform$path.sep))
if(action=="prepare") {
  old <- readRDS(file.path(parent,"B_chi5/fit.rds"))
  input <- readRDS(file.path(root,"results/gls_pilot_benchmarks_20261211/input.rds"))
  stopifnot(identical(unname(input$Y[1:48,]),unname(old$Y)),
    identical(input$covariates[1:48,],old$covariates),identical(input$pairs,old$base_pairs))
  cfg <- old$control;cfg$discount_grid <- seq(.50,.99,length.out=10L);cfg$discount_prior <- rep(.1,10L)
  keys <- setdiff(names(cfg),c("discount_grid","discount_prior"))
  stopifnot(identical(cfg[keys],old$control[keys]),cfg$chi_update_steps==5L,
    identical(cfg$discount_grid,cfg$discount_grid[order(cfg$discount_grid)]))
  input$control <- cfg;input$label <- old$label
  saveRDS(input,file.path(out,"input.rds"))
  plan <- list(control=cfg,lags=input$lags,lag_mode="separate",regions=ncol(input$Y),
    base_relationships=nrow(input$pairs),training_rows=input$split$train,
    changed_model_setting="discount_grid only; equal prior mass retained",previous_run=file.path(parent,"B_chi5"),
    input_md5=unname(tools::md5sum(file.path(out,"input.rds"))),
    package_version=as.character(packageVersion("bdynets")),
    library_md5=tools::md5sum(list.files(find.package("bdynets"),recursive=TRUE,full.names=TRUE)))
  saveRDS(plan,file.path(out,"plan.rds"));jsonlite::write_json(plan,file.path(out,"plan.json"),auto_unbox=TRUE,pretty=TRUE,digits=16)
  write.csv(data.frame(discount=cfg$discount_grid,prior_probability=cfg$discount_prior),file.path(out,"discount_grid.csv"),row.names=FALSE)
  capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
  print(cfg$discount_grid);quit(save="no")
}
input <- readRDS(file.path(out,"input.rds"));plan <- readRDS(file.path(out,"plan.rds"));cfg <- plan$control
stopifnot(identical(plan$input_md5,unname(tools::md5sum(file.path(out,"input.rds")))),
  identical(plan$library_md5,tools::md5sum(list.files(find.package("bdynets"),recursive=TRUE,full.names=TRUE))))
call_fit <- function(cfg,path=NULL,resume=FALSE)gls_fit_general(input$Y,input$graph,input$covariates,
  train_rows=input$split$train,pre_history=input$pre_history,pairs=input$pairs,
  control=cfg,lags=input$lags,lag_mode="separate",label=input$label,max_workers=4L,
  checkpoint_dir=path,checkpoint_every=250L,chunk_size=250L,resume=resume)
if(action=="smoke") {
  cfg$n_iter <- 60L;cfg$burn_mcmc <- 20L;cfg$n_chains <- 1L;cfg$parallel_chains <- FALSE;cfg$progress_every <- 0L
  cfg$predictive_draws <- 20L
  fit <- call_fit(cfg)
  stopifnot(identical(fit$control$discount_grid,seq(.5,.99,length.out=10L)),
    all(fit$discount %in% cfg$discount_grid))
  pred <- predict(fit,rows=input$split$validation)
  stopifnot(all(is.finite(pred$lambda)))
  saveRDS(fit,file.path(out,"smoke_fit.rds"));writeLines("PASS",file.path(out,"SMOKE_PASS"))
  cat("WIDE DISCOUNT SMOKE PASS\n");quit(save="no")
}
stopifnot(action %in% c("run","resume"),file.exists(file.path(out,"SMOKE_PASS")))
status <- function(stage,...)jsonlite::write_json(c(list(stage=stage,pid=Sys.getpid(),
  time_utc=format(Sys.time(),tz="UTC",format="%Y-%m-%d %H:%M:%S")),list(...)),
  file.path(out,"status.json"),auto_unbox=TRUE,pretty=TRUE)
tryCatch({
  status("sampling",discount_grid=cfg$discount_grid,n_iter=cfg$n_iter,warmup=cfg$burn_mcmc)
  fit <- call_fit(cfg,file.path(out,"checkpoints"),resume=action=="resume")
  saveRDS(fit,file.path(out,"fit.rds"));status("postprocessing",sampling_seconds=fit$elapsed)
  code <- system2(file.path(R.home("bin"),"Rscript.exe"),
    c("--vanilla",shQuote(file.path(root,"scripts/postprocess_gls_discount050_099.R"))),
    stdout=file.path(out,"postprocess.log"),stderr=file.path(out,"postprocess_errors.log"))
  if(code!=0L)stop("Postprocessing failed; posterior draws preserved")
  code <- system2(file.path(R.home("bin"),"Rscript.exe"),
    c("--vanilla",shQuote(file.path(root,"scripts/compare_gls_discount050_099.R"))),
    stdout=file.path(out,"comparison.log"),stderr=file.path(out,"comparison_errors.log"))
  if(code!=0L)stop("Comparison failed; posterior draws preserved")
  status("complete",sampling_seconds=fit$elapsed);writeLines("COMPLETE",file.path(out,"COMPLETE"))
},error=function(e){status("failed",error=conditionMessage(e));writeLines(conditionMessage(e),file.path(out,"ERROR.txt"));stop(e)})
