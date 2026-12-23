# PeMS adapter of frozen Divvy / Simulation 1 functions; no source edits.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 4:5)
schedule <- if (length(args)==5L) match.arg(args[5],c("full","pilot","smoke")) else "full"
expected <- if (schedule=="full") 51544L else 3455L
input_file <- normalizePath(args[1],winslash='/'); simulation_script <- normalizePath(args[2],winslash='/')
out <- args[3]; dir.create(out,recursive=TRUE,showWarnings=FALSE); workers<-as.integer(args[4])
definitions<-parse(simulation_script)
deps<-c('cfg','clamp','log_mean_exp','systematic_resample','tune_one_candidate','filter_one_edge','poisson_deviance')
for(n in deps) { hit<-vapply(definitions,function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name(n)),logical(1));stopifnot(sum(hit)==1);eval(definitions[[which(hit)]],.GlobalEnv) }
original_tune<-tune_one_candidate; original_filter<-filter_one_edge
systematic_resample<-function(weight) {n<-length(weight);u<-(runif(1)+0:(n-1))/n;cs<-pmin(cumsum(weight),1);cs[n]<-1;pmin(findInterval(u,cs)+1L,n)}
draw_predictive_counts<-function(n,size,prob) {z<-size==0;r<-numeric(n);if(any(!z))r[!z]<-stats::rnbinom(sum(!z),size[!z],prob[!z]);r}
masked_prior<-function(y,q,cfg) {ii<-seq_len(cfg$prior_window);v<-y[ii][q[ii]];if(!length(v))v<-y[seq_len(cfg$train_end)][q[seq_len(cfg$train_end)]];if(!length(v))return(.1);max(mean(v),.1)}
# Insert missing-observation transitions without changing the all-valid recursion.
change_body<-function(fun,tuning) {
 b<-as.list(body(fun))
 pos<-which(vapply(b,function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name('prior_mean')),logical(1)))
 b[[pos]]<-if(tuning)quote(prior_mean<-vapply(seq_len(ncol(Y)),function(j)masked_prior(Y[,j],QUALITY[,j],cfg),numeric(1)))else quote(prior_mean<-masked_prior(y,edge_quality,cfg))
 walk<-function(x) {
  if(!is.call(x))return(x)
  if(identical(x[[1]],as.name('{'))) {
   a<-as.list(x);r<-list(a[[1]])
   for(v in a[-1]) {
    # Tuning skips likelihood/update for missing counts. Forecasting also emits its predictive interval first.
    if(is.call(v)&&identical(v[[1]],as.name('<-'))&&identical(v[[2]],as.name(if(tuning)'loglik' else 'centre')))
     r[[length(r)+1]]<-if(tuning)quote(if(!QUALITY[tt,edge]) {aa<-prior_shape;bb<-prior_rate;next})else quote(if(!edge_quality[tt]) {log_score[test_index]<-NA_real_;aa<-prior_shape;bb<-prior_rate;next})
    r[[length(r)+1]]<-walk(v)
   };return(as.call(r))
  };as.call(lapply(as.list(x),walk))
 }
 body(fun)<-walk(as.call(b))
 if(tuning) {b<-as.list(body(fun));b[[length(b)]]<-quote(score / colSums(QUALITY[(cfg$train_end+1L):cfg$validation_end,,drop=FALSE]));body(fun)<-as.call(b)}
 fun
}
tune_one_candidate<-change_body(tune_one_candidate,TRUE)
filter_one_edge<-change_body(filter_one_edge,FALSE)
environment(filter_one_edge)<-list2env(list(rnbinom=draw_predictive_counts),parent=.GlobalEnv)
# Exact all-valid replay against original functions, including RNG stream.
cfg_check<-cfg;cfg_check$train_end<-30L;cfg_check$validation_end<-40L;cfg_check$total<-50L
Ycheck<-matrix(rep(c(2,5,1,7,3),20),50,2);QUALITY<-matrix(TRUE,50,2);edge_quality<-rep(TRUE,50)
spec<-data.frame(discount_centre=.9,ar_coefficient=.8,innovation_sd=.05)
stopifnot(isTRUE(all.equal(original_tune(Ycheck,spec,30,123,cfg_check),tune_one_candidate(Ycheck,spec,30,123,cfg_check),tolerance=0)))
stopifnot(isTRUE(all.equal(original_filter(Ycheck[,1],rep(NA_real_,50),spec,30,123,cfg_check),filter_one_edge(Ycheck[,1],rep(NA_real_,50),spec,30,123,cfg_check),tolerance=0)))
d<-readRDS(input_file);Y<-as.matrix(d$Y);colnames(Y)<-as.character(d$series_labels);QUALITY<-as.matrix(d$quality_mask);test<-d$split$test
if (schedule=="full" && ncol(Y)!=184L) {
  stopifnot(all(QUALITY),all(is.finite(Y) & Y>=0),length(test)==288L)
  expected <- length(test)*ncol(Y)
}
if (identical(d$dataset, "bay225")) {
  stopifnot(schedule=="pilot",identical(dim(Y),c(960L,225L)),identical(test,481:960),all(QUALITY))
  expected <- 108000L
}
cfg$train_end<-max(d$split$train);cfg$validation_end<-max(d$split$validation);cfg$total<-nrow(Y);cfg$signals<-NULL
if (schedule=="pilot") {
  cfg$tuning_particles <- 80L
  cfg$final_particles <- 500L
} else if (schedule=="smoke") {
  cfg$tuning_particles <- 20L
  cfg$final_particles <- 40L
  cfg$discount_centres <- head(cfg$discount_centres,2L)
  cfg$ar_coefficients <- cfg$ar_coefficients[1L]
  cfg$innovation_sds <- cfg$innovation_sds[1L]
}
grid<-expand.grid(discount_centre=cfg$discount_centres,ar_coefficient=cfg$ar_coefficients,innovation_sd=cfg$innovation_sds,KEEP.OUT.ATTRS=FALSE)
cache<-file.path(out,'cache');dir.create(cache,showWarnings=FALSE)
atomic_save<-function(x,p) {tmp<-tempfile(tmpdir=dirname(p));saveRDS(x,tmp);stopifnot(file.rename(tmp,p))}
manifest<-list(input_md5=unname(tools::md5sum(input_file)),source_md5=unname(tools::md5sum(simulation_script)),cfg=cfg,grid=grid,mask='Skip invalid assimilation; equal one-record transitions.',fallback='Pooled validation log score for nodes without valid validation outcomes',all_valid_replay='exact')
mp<-file.path(out,'settings.rds');if(file.exists(mp))stopifnot(identical(readRDS(mp),manifest))else saveRDS(manifest,mp)
tune_path<-function(i)file.path(cache,sprintf('candidate_%03d.rds',i))
chunk_path<-function(i)file.path(cache,sprintf('test_chunk_%03d.rds',i))
tune_worker<-function(i) {z<-tune_one_candidate(Y,grid[i,,drop=FALSE],cfg$tuning_particles,cfg$seed+10000L*i,cfg);stopifnot(all(is.finite(z[colSums(QUALITY[(cfg$train_end+1L):cfg$validation_end,,drop=FALSE])>0])));atomic_save(z,tune_path(i));i}
forecast_worker<-function(i) {v<-lapply(groups[[i]],function(j) {edge_quality<<-QUALITY[,j];filter_one_edge(Y[,j],rep(NA_real_,nrow(Y)),grid[best[j],,drop=FALSE],cfg$final_particles,cfg$seed+100000L+j,cfg)});atomic_save(v,chunk_path(i));i}
run<-function() {
 cl<-parallel::makePSOCKcluster(workers,rscript_args='--vanilla');on.exit(parallel::stopCluster(cl))
 parallel::clusterExport(cl,c('Y','QUALITY','grid','cfg','cache',setdiff(deps,'cfg'),'masked_prior','draw_predictive_counts','atomic_save','tune_path','chunk_path','tune_worker','forecast_worker'))
 ids<-seq_len(nrow(grid));remaining<-ids[!file.exists(vapply(ids,tune_path,character(1)))]
 message('Tuning ',length(remaining),' candidates with ',workers,' workers at ',Sys.time());flush.console()
 if(length(remaining))parallel::parLapplyLB(cl,remaining,tune_worker,chunk.size=1L)
 scores<-t(vapply(ids,function(i)readRDS(tune_path(i)),numeric(ncol(Y))))
 nv<-colSums(QUALITY[d$split$validation,,drop=FALSE]);has<-nv>0;pooled<-drop(scores[,has,drop=FALSE]%*%nv[has])/sum(nv)
 best<-rep(which.max(pooled),ncol(Y));best[has]<-apply(scores[,has,drop=FALSE],2,which.max)
 write.csv(data.frame(series=colnames(Y),grid[best,],candidate=best,valid_validation=nv,pooled_fallback=!has),file.path(out,'selected_hyperparameters.csv'),row.names=FALSE)
 groups<-unname(split(seq_len(ncol(Y)),ceiling(seq_len(ncol(Y))/8)))
 parallel::clusterExport(cl,c('best','groups'),envir=environment())
 ii<-seq_along(groups);remaining<-ii[!file.exists(vapply(ii,chunk_path,character(1)))]
 message('Forecasting ',length(remaining),' groups at ',Sys.time())
 if(length(remaining))parallel::parLapplyLB(cl,remaining,forecast_worker,chunk.size=1L)
 pred<-unlist(lapply(ii,function(i)readRDS(chunk_path(i))),recursive=FALSE)
 getm<-function(k)vapply(pred,'[[',numeric(length(test)),k)
 mu<-getm('Prediction');lo<-getm('Lower95');hi<-getm('Upper95');ls<-getm('LogPredictive');obs<-Y[test,,drop=FALSE];ok<-QUALITY[test,,drop=FALSE]
 stopifnot(sum(ok)==expected,all(is.finite(mu)),all(mu>=0),all(is.finite(ls[ok])))
 dev<-poisson_deviance(obs,mu)
 metrics<-data.frame(Method='sa-PGSS',Cells=sum(ok),Deviance=mean(dev[ok]),MAE=mean(abs(obs-mu)[ok]),RMSE=sqrt(mean((obs-mu)[ok]^2)),Log_score=mean(ls[ok]),Coverage95=mean((obs>=lo&obs<=hi)[ok]),Width95=mean((hi-lo)[ok]))
 saveRDS(list(mean=mu,lower=lo,upper=hi,log_score=ls,rows=test,input_md5=manifest$input_md5),file.path(out,'forecasts.rds'))
 write.csv(mu,file.path(out,'test_rates.csv'),row.names=FALSE)
 write.csv(metrics,file.path(out,'test_metrics.csv'),row.names=FALSE)
 saveRDS(list(status='complete',cells=sum(ok),candidates=nrow(grid),completed=Sys.time(),all_valid_replay='exact'),file.path(out,'completion.rds'));print(metrics)
}
run()
