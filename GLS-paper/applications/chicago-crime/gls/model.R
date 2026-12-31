# Fit the frozen Chicago specifications. No dependence on previous local fits or scores.
sdir=dirname(normalizePath(gsub("~+~"," ",sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]),fixed=TRUE)))
arg=commandArgs(TRUE)
if(any(!grepl("^--[a-z-]+=",arg)))stop("Expected --name=value arguments")
opt=setNames(sub("^--[^=]+=","",arg),sub("^--([^=]+)=.*","\\1",arg))
defaults=c(model="adaptive_gls",data=dirname(sdir),out=file.path(sdir,"output/manuscript-10chains"),iterations="12000",burn="6000",thin="5",chains="10",workers="10",seed="20261212","predictive-draws"="2000")
stopifnot(!anyDuplicated(names(opt)),all(names(opt)%in%names(defaults)));defaults[names(opt)]=opt
model=defaults[["model"]];stopifnot(model%in%c("gls","adaptive_gls"))
par0=as.integer(defaults[4:10]);stopifnot(all(is.finite(par0)),all(par0==as.numeric(defaults[4:10])))
N=par0[1];burn=par0[2];thin=par0[3];nc=par0[4];workers=par0[5];seed=par0[6];np=par0[7]
stopifnot(burn>=0,burn<N,thin>=1,(N-burn)%%thin==0,nc>=2,np>=nc,np%%nc==0,np<=nc*(N-burn)/thin,workers>=1)
library(bdynets);library(digest)
stopifnot(all(c("lags","lag_counts")%in%names(formals(gls_fit_general))))
data_dir=file.path(normalizePath(defaults[["data"]]),"data")
dir.create(defaults[["out"]],showWarnings=FALSE,recursive=TRUE);out=normalizePath(defaults[["out"]])
source(file.path(sdir,"../../results.R"))
dest=fit_path(out,model);dir.create(dest,recursive=TRUE,showWarnings=FALSE)
atomic=function(obj,path){dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE);tmp=tempfile(tmpdir=dirname(path));on.exit(unlink(tmp));saveRDS(obj,tmp);stopifnot(identical(obj,readRDS(tmp)),file.rename(tmp,path))}
countpath=file.path(data_dir,"counts_monthly.csv");graphpath=file.path(data_dir,"adjacency_binary.csv")
tab=read.csv(countpath,check.names=FALSE);raw=as.matrix(tab[,-(1:2)]);A=as.matrix(read.csv(graphpath,row.names=1,check.names=FALSE))
stopifnot(identical(dim(raw),c(72L,552L)),identical(colnames(raw),rownames(A)),identical(colnames(A),rownames(A)),all(A==t(A)),all(A%in%0:1),all(diag(A)==0),all(raw>=0&raw==floor(raw)),all(as.Date(tab$date)==seq(as.Date("2010-01-01"),by="month",length.out=72)))
idx=13:72;Y=raw[idx,,drop=FALSE];k=ncol(Y);tr=1:36;post=37:60;dates=as.Date(tab$date[idx]);Q0=cbind(trend=(idx-30)/18,sin12=sin(2*pi*idx/12),cos12=cos(2*pi*idx/12))
recent0=log1p(t(vapply(1:60,function(t)colMeans(raw[t:(t+11),,drop=FALSE]),numeric(k))))
recent=recent0-mean(recent0[tr,]);stopifnot(max(abs(recent0[49,]-log1p(colMeans(Y[37:48,]))))<1e-12)
graph=gls_graph(data.frame(name=colnames(Y)),A)
ij=which(A>0|diag(k)==1,arr.ind=TRUE)
P=do.call(rbind,lapply(1:2,function(l)data.frame(target=ij[,1],source=ij[,2],lag=as.integer(l),affinity=1)))
P$pair_id=seq_len(nrow(P));P$pair=paste(P$source,P$target,P$lag,sep="-");P=P[order(P$lag,P$target,P$source),];stopifnot(nrow(P)==6416)
Q=if(model=="gls") Q0 else cbind(Q0,time=1:60)
cfg=gls_control("quick",backend="cpp", selection=bdynets:::.gls_launcher_selection(), nb_size_prior=bdynets:::.gls_launcher_prior(), dss_weight="fisher",n_iter=N,burn_mcmc=burn,n_chains=nc,parallel_chains=workers>1L,thin=thin,seed=seed,progress_every=if(N>=1000)500L else 0L,
 fixed_tau=NULL,affinity_model="graph_laplace",discount_update="conditional",discount_grid=c(.9,.95,.98,.995),state_block_substeps=1L,predictive_draws=np)
stopifnot(cfg$hybrid_sampler,cfg$graph_laplace_rho0==.9,cfg$static_network,cfg$factor_dim==1L,cfg$initialization=="baseline")
source(file.path(sdir,"baseline.R"))
pkg=find.package("bdynets");files=c(countpath,graphpath,file.path(sdir,c("model.R","baseline.R")),file.path(pkg,"R/bdynets.rdb"),list.files(file.path(pkg,"libs"),"\\.(so|dll)$",full.names=TRUE,recursive=TRUE))
hh=vapply(files,digest,character(1),file=TRUE,algo="sha256");names(hh)=basename(files)
manifest=list(model=model,config=cfg,hashes=hh,package=as.character(packageVersion("bdynets")),train_dates=dates[tr],forecast_dates=dates[post],version=1L)
ip=file.path(dest,"inputs.rds");if(file.exists(ip)){if(!identical(manifest,readRDS(ip)))stop("Run manifest changed; use a new output directory")}else atomic(manifest,ip)
fp=file.path(dest,"fit.rds");cp=file.path(dest,"checkpoint")
env=if(model=="gls")asNamespace("bdynets") else make_sampler(model,cfg,dest)
if(file.exists(fp)){fit=readRDS(fp)}else{
 fit=env$gls_fit_general(Y,graph,Q,tr,pre_history=raw[11:12,],pairs=P,control=cfg,max_workers=workers,checkpoint_dir=cp,checkpoint_every=500L,chunk_size=100L,resume=file.exists(file.path(cp,"run.rds")))
 fit$X[,colSums(abs(fit$X[tr,,drop=FALSE]))==0]=0
 stopifnot(all(fit$pairs$predictor==P$source+(P$lag-1L)*k),all(fit$lags==1:2))
 atomic(fit,fp)
}
if (cfg$selection=="amplitude") {
 # Keep the exact values for the study. The CSV is only for display.
 screen=bdynets::gls_screen(fit)
 atomic(list(inputs=digest(file=ip,algo="sha256"),fit=digest(file=fp,algo="sha256"),
             sha256=digest(screen,algo="sha256",serializeVersion=2),screen=screen),
        file.path(dest,"amplitude-screen.rds"))
 bdynets::bdynets_atomic_write(file.path(dest,"amplitude-screen.csv"),
  function(path) write.csv(screen,path,row.names=FALSE))
}
source(file.path(sdir,"forecast.R"),local=TRUE)
