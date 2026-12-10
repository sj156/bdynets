# Fit once, then score GLS and the validation-selected GLSS on the same test cells.
path <- normalizePath(gsub("~+~"," ",sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1]),fixed=TRUE))
here <- dirname(path)
source(file.path(here,"environment.R")); source(file.path(here,"evaluation.R"))
args <- commandArgs(TRUE)
smoke <- "smoke" %in% args
out <- file.path(Sys.getenv("PEMS_RESULTS_DIR",file.path(project,"results")),if(smoke)"workday_lag1_480_grid8_smoke" else "workday_lag1_480_grid8_n20000_b15000")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
input_path <- file.path(project,"data/workday-input.rds")
d <- readRDS(input_path)
settings <- d$control
settings$discount_grid <- (2:9)/10
settings$discount_prior <- rep(1/8,8)
settings$discount_update <- "conditional"
stopifnot(settings$n_iter==20000L,settings$burn_mcmc==15000L,settings$n_chains==3L,
          is.null(settings$fixed_tau),all(d$time_steps==1L))
if(smoke) {
    settings$n_iter<-12L;settings$burn_mcmc<-8L;settings$n_chains<-2L
    settings$dss_validation_draws<-3L;settings$dss_max_draws<-4L
    settings$dss_n_lambda<-3L;settings$predictive_draws<-4L
}
cfg <- do.call(bdynets::gls_control,c(list(profile="default"),settings))
pair <- do.call(rbind,lapply(c(1L,480L),function(n)transform(d$pairs,lag=n,pair=paste0(pair," [lag ",n,"]"))))
pair$pair_id <- seq_len(nrow(pair))
stopifnot(nrow(pair)==876L,!anyDuplicated(pair[c("source","target","lag")]))
for(n in c(1L,480L)) {
    x <- d[[paste0("lag",n,"_counts")]]
    target <- (n+1L):nrow(d$Y)
    prior <- target-n
    ok <- d$quality_mask[prior,,drop=FALSE]
    stopifnot(all(x[target,,drop=FALSE][ok]==d$Y_raw[prior,,drop=FALSE][ok]))
}
run <- function() {
    lock<-filelock::lock(file.path(out,".pipeline.lock"),timeout=0)
    if(is.null(lock))stop("Already running")
    on.exit(filelock::unlock(lock))
    workers <- if(smoke) 2L else as.integer(Sys.getenv("PEMS_CORES","4"))
    lib <- find.package("bdynets")
    files <- c(input_path,path,file.path(here,c("environment.R","evaluation.R")),
               c(getLoadedDLLs()[["bdynets"]][["path"]],file.path(lib,c("R/bdynets.rdb","R/bdynets.rdx"))))
    identity <- list(source_sha256=setNames(vapply(files,function(p)digest::digest(file=p,algo="sha256"),character(1)),files),control=cfg)
    config <- file.path(out,"application_configuration.rds")
    if(file.exists(config)) stopifnot(identical(readRDS(config)$identity,identity)) else
      atomic_rds(list(identity=identity,input=input_path,started=Sys.time()),config)
    fitfile <- file.path(out,"fit_index.rds")
    if(file.exists(fitfile)) fit<-readRDS(fitfile) else {
        status(out,"fitting","Workday lags 1 + 480; eight discounts 0.2 to 0.9")
        cp <- file.path(out,"checkpoints")
        fit <- bdynets::gls_fit_general(d$Y,d$graph,d$covariates,train_rows=d$split$train,
            pairs=pair,means=d$means,pre_history=d$pre_history,control=cfg,
            lag1_counts=d$lag1_counts,lag480_counts=d$lag480_counts,time_steps=d$time_steps,quality_mask=d$quality_mask,
            draw_dir=file.path(out,"draws"),checkpoint_dir=cp,checkpoint_every=if(smoke)4L else 100L,
            chunk_size=if(smoke)4L else 100L,max_workers=cfg$n_chains,resume=file.exists(file.path(cp,"run.rds")))
        stopifnot(identical(ncol(fit$X),368L),identical(fit$pairs$predictor,as.integer(pair$source+(pair$lag==480L)*184L)))
        atomic_rds(fit,fitfile)
    }
    status(out,"path_validation","Computing masked validation losses")
    pathfit<-expanded_dss(fit,d,out,workers)
    frames<-list()
    for(method in c("GLS","GLSS")) {
        filename<-file.path(out,paste0("summary_",method,".rds"))
        if(!file.exists(filename)) {
            pred<-predict(fit,rows=d$split$test,conditioning_rows=d$split$validation,
                          d=if(method=="GLSS")pathfit$d else NULL,label=method)
            atomic_rds(bdynets::gls_forecast_summary(pred,d$Y,quantile_type=1L),filename)
        }
        f<-readRDS(filename);ind<-cbind(f$row,f$series);f$model<-method
        f$observed<-d$Y_raw[ind];f$valid<-d$quality_mask[ind];f$timestamp<-d$time_labels[f$row]
        f$date<-substr(f$timestamp,1,10);stopifnot(sum(f$valid)==51544L,all(is.finite(f$mean_intensity)))
        frames[[method]]<-f
    }
    all<-do.call(rbind,frames);atomic_csv(all,file.path(out,"path_predictions.csv"))
    atomic_csv(score_frames(all),file.path(out,"path_metrics.csv"))
    status(out,"path_complete","GLS and DSS path complete")
}
tryCatch(run(),error=function(e){status(out,"failed",conditionMessage(e));stop(e)})
