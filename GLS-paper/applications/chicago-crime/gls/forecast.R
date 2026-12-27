# Produce rolling one-step forecasts before assimilating each monthly outcome.
# Keep the fit and the forecast fingerprints separate so verified fits can be rescored.
outpath=file.path(dest,"forecasts.rds")
forecast_hash=digest::digest(file.path(sdir,"forecast.R"),file=TRUE,algo="sha256")
if(file.exists(outpath)){
 prev=readRDS(outpath)
 if(!identical(prev$manifest,manifest)||!identical(prev$forecast_hash,forecast_hash))stop("Existing forecast differs in provenance; use a fresh output directory.")
 cat("Verified cached",model,"forecast\n")
}else{
cid=bdynets:::.gls_general_chain_ids(fit)
stopifnot(all(table(cid)==(N-burn)/thin),length(unique(cid))==nc)
dr=gls_read_general_draws(fit,c("tau","chi","network_rms","discount",if (!is.null(cfg$nb_size_prior)) "nb_size"))
dm=cbind(nb_size=dr$nb_size,tau=dr$tau,graph=dr$chi,network_rms=dr$network_rms,discount=dr$discount)
if(model!="gls"){
 ts=seq.int(burn+thin,N,by=thin);tt=do.call(rbind,lapply(seq_len(nc),function(i)readRDS(file.path(dest,paste0("trace-",i,".rds")))[ts,,drop=FALSE]));dm=cbind(dm,tt[,c("level","trend","sin","cos","rho","sd_level")])
}else{
 tmp=gls_read_general_draws(fit,c("alpha","gamma"))
 dm=cbind(dm,level=rowMeans(tmp$alpha),trend=rowMeans(tmp$gamma[,,1]),sin=rowMeans(tmp$gamma[,,2]),cos=rowMeans(tmp$gamma[,,3]),sd_level=apply(tmp$alpha,1,sd))
 rm(tmp)
}
di=do.call(rbind,lapply(colnames(dm),function(nm){
 z=matrix(dm[,nm],ncol=nc)
 data.frame(what=nm,mean=mean(z),sd=sd(z),rhat=as.numeric(posterior::rhat(z)),ess=as.numeric(posterior::ess_bulk(z)),ess_tail=as.numeric(posterior::ess_tail(z)),min_chain_mean=min(colMeans(z)),max_chain_mean=max(colMeans(z)))
}))
name="formal"
fc=env$predict_general_gls(fit,fit$X,fit$covariates,fit$Y,post,integer(),NULL,name,fit$signal,cfg)
lam=fc$lambda;yy=fc$y;obs=Y[post,];rownames(obs)=as.character(dates[post])
ids=bdynets:::.gls_general_draw_indices(cid,np,bdynets:::method_seed("general prediction",paste(name,fit$signal),cfg))
chainid=cid[ids];stopifnot(all(table(chainid)==np/nc),identical(dim(lam),c(24L,k,np)),all(is.finite(lam)))
stopifnot(identical(fc$nb_size,dr$nb_size[ids]))
summary_nb=bdynets::gls_count_mixture_forecast(lam,obs,nb_size=fc$nb_size,draws=yy)
m=summary_nb$mean;lp=summary_nb$logprob;lo=summary_nb$lower;hi=summary_nb$upper
tq=apply(apply(yy,c(1,3),sum),1,quantile,c(.025,.975),type=1)
cm=lapply(seq_len(nc),function(ch){b=apply(lam[,,chainid==ch,drop=FALSE],1:2,mean);dimnames(b)=dimnames(obs);b})
dimnames(m)=dimnames(lp)=dimnames(lo)=dimnames(hi)=dimnames(obs);colnames(tq)=rownames(obs)
v=bdynets:::.gls_general_draw_view(fit,as.integer(tapply(seq_along(cid),cid,tail,1)),c("B","L","network_rms","beta_path"))
err=sapply(seq_len(nc),function(i){
 J=fit$X[tr,P$source+(P$lag-1L)*k]
 C=matrix(v$B[i,],nrow(J),nrow(P),byrow=TRUE)+tcrossprod(v$beta_path[i,,1],v$L[i,,1])
 abs(sqrt(mean(rowsum(t(J*C),P$target)^2))-v$network_rms[i])
})
stopifnot(max(err)<1e-7,max(abs(m-Reduce("+",cm)/nc))<1e-8,all(is.finite(lp)))
clips=do.call(rbind,lapply(list(1:12,13:24),function(j)c(lower=sum(lam[j,,]==exp(-15)),upper=sum(lam[j,,]==exp(12)))))
rownames(clips)=2014:2015
results=list(model=model,dates=dates[post],blocks=colnames(obs),obs=obs,m=m,lp=lp,lo=lo,hi=hi,tq=tq,means=cm,diag=di,clips=clips,seed=seed,draws=np,training=dates[tr],elapsed=fit$elapsed,workers=sapply(fit$chains,function(ch)ch$worker_pid),network_reconstruction=max(err),manifest=manifest,forecast_hash=forecast_hash,session=capture.output(sessionInfo()))
atomic(results,outpath);print(di);print(clips);cat("Saved",outpath,"\n")
}
