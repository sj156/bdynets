library(data.table)
setDTthreads(1)
source("../../results.R")
out=normalizePath(commandArgs(TRUE)[1])
competitor_root=if(length(commandArgs(TRUE))>1L)normalizePath(commandArgs(TRUE)[2])else out
d=readRDS(file.path(out,"data.rds"))$workday
if(competitor_root!=out)stopifnot(identical(readRDS(file.path(out,"data.rds"))$benchmark,readRDS(file.path(competitor_root,"data.rds"))$benchmark))
te=d$split$test
jobs=c("adaptive_gls","pnar","sa_pgss","stgcn","gwn")
scores=list()
for(job in jobs){
 f=file.path(job_path(if(job=="adaptive_gls")out else competitor_root,job),"predictions.csv")
 if(!file.exists(f))next
 z=fread(f,showProgress=FALSE)[period=="test"]
 if(job=="adaptive_gls")z[,model:="Adaptive GLS"]
 for(label in unique(z$model)){
  a=z[model==label][order(series,row)]
  stopifnot(nrow(a)==108000,all(a$valid),all(a$row==rep(te,225)),all(a$series==rep(1:225,each=480)),
            all(a$observed==as.vector(d$Y[te,])),all(is.finite(a$mean_intensity)),
            all(is.finite(a$log_score)),all(a$level==.95),all(a$count_upper>=a$count_lower))
  scores[[label]]=a[,.(model,row,series,observed,mean_intensity,count_lower,count_upper,log_score)]
 }
}
D=rbindlist(scores)
D[,day:=substr(d$time_labels[row],1,10)]
score=function(x,by)x[,.(cells=.N,MAE=mean(abs(observed-mean_intensity)),
 RMSE=sqrt(mean((observed-mean_intensity)^2)),NLPD=-mean(log_score),
 coverage95=mean(observed>=count_lower&observed<=count_upper),width95=mean(count_upper-count_lower)),by=by]
report=function(z,f)fwrite(z,file.path(out,"reports",paste0(f,".csv")))
if(nrow(D)){
 overall=score(D,"model")[order(MAE)]
 print(overall)
 report(overall,"comparison")
 report(score(D,"model,day"),"by-day")
 report(score(D,"model,series")[,section:=d$series_labels[series]],"by-section")
 report(score(D[observed>0],"model"),"positive-targets")
 report(score(D[observed==0],"model"),"zero-targets")
}
if(length(scores)!=6L)stop("Incomplete comparison. Inspect logs for missing jobs.")
