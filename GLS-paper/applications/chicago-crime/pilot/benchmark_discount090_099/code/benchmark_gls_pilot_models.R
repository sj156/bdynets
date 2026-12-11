root <- "D:/research/work/BDCN/divvy simulation"
out <- file.path(root,"results/gls_pilot_benchmarks_20261211")
runtime <- file.path(root,"results/gls_lags_1_3_12_chi5_20261211")
.libPaths(c(file.path(runtime,"library"),file.path(root,c(".R-library-bdynets",
  "runtime/study2-graph-laplace-20261201/library","runtime/R-library-posterior-20261114",
  "runtime/study4-four-metrics-20261204/library",".R-library-tests")),.libPaths()))
Sys.setenv(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
library(bdynets)
args <- commandArgs(TRUE);action <- args[1]
if(action=="prepare") {
  stopifnot(!dir.exists(out));dir.create(out);dir.create(file.path(out,"data"));dir.create(file.path(out,"code"));dir.create(file.path(out,"figures"))
  previous <- readRDS(file.path(runtime,"input.rds"))
  env <- new.env();load(file.path(root,"results/pnar_crime_pilot_20261211/data/crime.rda"),env)
  panel <- as.matrix(env$crime)[,previous$original_indices,drop=FALSE]
  colnames(panel) <- previous$graph$edges$name
  months <- 13:72
  q <- function(m)cbind(trend=(m-30)/18,sin12=sin(2*pi*m/12),cos12=cos(2*pi*m/12))
  input <- list(Y=panel[months,,drop=FALSE],pre_history=panel[1:12,,drop=FALSE],
    covariates=q(months),pre_covariates=q(1:12),graph=previous$graph,pairs=previous$pairs,
    dates=seq(as.Date("2010-01-01"),by="month",length.out=72)[months],
    split=list(train=1:36,validation=37:48,test=49:60),original_indices=previous$original_indices,
    lags=c(1L,3L,12L),gls_fit=file.path(runtime,"B_chi5/fit.rds"))
  stopifnot(identical(unname(input$Y[1:48,,drop=FALSE]),unname(previous$Y)),
    identical(input$covariates[1:48,],previous$covariates))
  saveRDS(input,file.path(out,"input.rds"))
  write_matrix <- function(x,nm)write.table(unname(x),file.path(out,"data",nm),sep=",",quote=FALSE,row.names=FALSE,col.names=FALSE)
  write_matrix(input$Y,"Y.csv");write_matrix(input$pre_history,"pre_history.csv")
  write_matrix(input$covariates,"Q.csv");write_matrix(input$pre_covariates,"pre_Q.csv");write_matrix(input$graph$A,"A.csv")
  jsonlite::write_json(list(regions=ncol(input$Y),training_targets=36L,validation_targets=12L,test_targets=12L,
    train_rows=1:36,validation_rows=37:48,test_rows=49:60,history=12L,lags=c(1,3,12),
    dates=as.character(input$dates),regions_names=input$graph$edges$name,
    neural_seeds=c(202612121L,202612122L,202612123L,202612124L,202612125L),
    neural_epochs=180L,neural_patience=24L,
    test_status="Exploratory: 2015 was viewed in earlier analysis; not used for this comparison's tuning"),
    file.path(out,"data/design.json"),auto_unbox=TRUE,pretty=TRUE)
  capture.output(sessionInfo(),file=file.path(out,"R_sessionInfo.txt"))
  cat("Prepared common 12-region panel: train 2011-13, validation 2014, exploratory test 2015.\n")
  quit(save="no")
}
stopifnot(action=="run")
input <- readRDS(file.path(out,"input.rds"));Y <- input$Y;sp <- input$split;obs <- Y[sp$test,,drop=FALSE]
forecasts <- list();timing <- list()
fit <- readRDS(input$gls_fit)
z <- gls_lag_predictors(unname(Y),sp$train,unname(input$pre_history),lags=input$lags,lag_mode="separate")
stopifnot(identical(unname(z$X[1:48,]),unname(fit$X)),
  identical(unname(Y[1:48,]),unname(fit$Y)),identical(input$covariates[1:48,],fit$covariates))
view <- fit;view$Y <- Y;view$X <- z$X;view$covariates <- input$covariates
cfg <- fit$control;cfg$predictive_draws <- 2000L
start <- Sys.time();pred <- predict(view,rows=sp$test,conditioning_rows=sp$validation,control=cfg)
forecasts$GLS <- gls_poisson_mixture_forecast(pred$lambda,obs,draws=pred$y)
timing$GLS <- list(fit_seconds=fit$elapsed,predict_seconds=as.numeric(difftime(Sys.time(),start,units="secs")))
cfg$dss_max_draws <- 800L;cfg$dss_validation_draws <- 600L;cfg$dss_n_lambda <- 50L
start <- Sys.time();dss <- gls_experiment_dss(view,sp$validation,block_length=3L,control=cfg)
pred_sparse <- predict(view,rows=sp$test,conditioning_rows=sp$validation,d=dss$d,control=cfg,label="GLSS chi5 benchmark")
forecasts$GLSS <- gls_poisson_mixture_forecast(pred_sparse$lambda,obs,draws=pred_sparse$y)
timing$GLSS <- list(fit_seconds=fit$elapsed,selection_and_predict_seconds=as.numeric(difftime(Sys.time(),start,units="secs")))
saveRDS(list(dss=dss,control=cfg),file.path(out,"GLSS_selection.rds"))
write.csv(cbind(view$pairs,selected=dss$d>cfg$dss_zero_tolerance,multiplier=dss$d),file.path(out,"GLSS_selected_terms.csv"),row.names=FALSE)
cat("GLS and GLSS forecasts completed\n")
slice <- function(fc,rows)lapply(fc[c("mean","logprob","lower","upper")],function(z)z[rows,,drop=FALSE])
candidates <- list();selection <- list()
for(order in 1:2)for(pooled in c(FALSE,TRUE)) {
  tag <- paste0("logPNAR",order,if(pooled)"_pooled" else "_individual")
  start <- Sys.time()
  fc <- tryCatch(gls_pnar_forecast(Y,input$graph,input$covariates,sp$train,c(sp$validation,sp$test),
    order=order,pooled=pooled,pre_history=input$pre_history),error=function(e){
      writeLines(conditionMessage(e),file.path(out,paste0(tag,"_error.txt")));NULL})
  if(is.null(fc))next
  val <- slice(fc,1:12);test <- slice(fc,13:24)
  candidates[[tag]] <- list(validation=val,test=test,coefficients=fc$coefficients)
  selection[[tag]] <- data.frame(candidate=tag,order=order,pooled=pooled,
    validation_NLPD=-mean(val$logprob),validation_MAE=mean(abs(val$mean-Y[sp$validation,,drop=FALSE])),
    seconds=as.numeric(difftime(Sys.time(),start,units="secs")))
}
select <- do.call(rbind,selection);stopifnot(nrow(select)>0L)
pick <- select$candidate[which.min(select$validation_NLPD)]
select$selected <- select$candidate==pick
write.csv(select,file.path(out,"PNAR_validation_selection.csv"),row.names=FALSE)
saveRDS(candidates,file.path(out,"PNAR_candidates.rds"))
forecasts[[paste0("PNAR_selected_",pick)]] <- candidates[[pick]]$test
timing$PNAR <- list(candidate_fit_seconds=sum(select$seconds),selected=pick)
cat("PNAR selected on 2014:",pick,"\n")
start <- Sys.time()
forecasts[["sa-PGSS"]] <- gls_sa_pgss(Y,sp$train,sp$validation,sp$test,
  tuning_particles=300L,particles=2000L,seed=202612120L)
timing[["sa-PGSS"]] <- list(fit_and_filter_seconds=as.numeric(difftime(Sys.time(),start,units="secs")))
write.csv(forecasts[["sa-PGSS"]]$selected,file.path(out,"saPGSS_selected_parameters.csv"),row.names=FALSE)
mu <- matrix(rep((colSums(Y[sp$train,,drop=FALSE])+.5)/(length(sp$train)+.5),each=12),12,ncol(Y))
forecasts$Smoothed_training_mean <- list(mean=mu,logprob=matrix(dpois(obs,mu,log=TRUE),12,ncol(Y)),
  lower=qpois(.025,mu),upper=qpois(.975,mu))
forecasts$Seasonal_naive <- list(mean=Y[sp$test-12L,,drop=FALSE])
for(nm in names(forecasts))stopifnot(identical(dim(forecasts[[nm]]$mean),dim(obs)),all(is.finite(forecasts[[nm]]$mean)))
saveRDS(forecasts,file.path(out,"R_forecasts.rds"))
saveRDS(list(GLS=pred,GLSS=pred_sparse),file.path(out,"GLS_predictive_draws.rds"))
jsonlite::write_json(timing,file.path(out,"R_timing.json"),auto_unbox=TRUE,pretty=TRUE)
writeLines("COMPLETE",file.path(out,"R_COMPLETE"))
cat("R BENCHMARKS COMPLETE\n")
