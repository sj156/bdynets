# Adaptive Chicago specification. Keep the installed network prior and hybrid sampler intact.
make_sampler=function(model,cfg,dest){
 stopifnot(identical(model,"adaptive_gls"));with_recent=TRUE
 # U is the intercept and the three calendar columns. The recent slope has a common N(0,1) prior.
 U=cbind(1,Q0[tr,]);d=ncol(U);allow=seq_len(d);p=length(allow)
 slab=.5;prior=c(log(mean(Y[tr,])),rep(0,d-1));pr=1/c(3,rep(1,d-1))^2
 R=recent[tr,];ids0=split(seq_len(nrow(P)),factor(P$target,levels=seq_len(k)))
 blocks=split(1:k,ceiling((1:k)/36))
 ns=asNamespace("bdynets");env=new.env(parent=ns)
 for(key in c("gls_fit_general","fit_general_gls","fit_general_chain","predict_general_gls",".gls_general_prediction_design")){
  f=get(key,ns);environment(f)=env;env[[key]]=f}
 if(with_recent)env$baseline_general=function(alpha,gamma,Q){
  stopifnot(ncol(Q)==4L,all(gamma[,4]==gamma[1,4]))
  bdynets:::baseline_general(alpha,gamma[,1:3,drop=FALSE],Q[,1:3,drop=FALSE])+recent[Q[,4],,drop=FALSE]*gamma[1,4]
 }
 env$newstate=function(n){
  e=new.env(parent=emptyenv());e$b=prior;e$z=matrix(0,k,1L);e$g=log(slab);e$rho=0
  e$trace=matrix(0,n,9,dimnames=list(NULL,c("level","trend","sin","cos","rho","sd_level","sd_trend","sd_sin","sd_cos")))
  e}
 env$update_general_targets_with_reference=function(ystar,X,Q,Y,beta,omega,pairs,prior_var,means,current,discount,ref,pcn_step,cfg,ids,H,offset){
  e=parent.frame()$extra;draw=bdynets:::.gls_pcn_precision;accept=bdynets:::accept_reference
  a=cbind(current$alpha,current$gamma[,1:3,drop=FALSE]);n=0L;proposed=0L
  dev=sweep(a,2,e$b,"-");localdev=dev[,1,drop=FALSE]
  z=e$z;g=e$g
  ll=function(z,g){h=sweep(sweep(exp(-2*z),2,exp(-2*g),"*"),2,1/slab^2,"+");.5*(log(h)-localdev^2*h)}
  lp=function(x)x-log1p(exp(2*x))
  for(step in 1:2){
   zz=z+rnorm(k,0,1.05);take=log(runif(k))<ll(zz,g)-ll(z,g)+lp(zz)-lp(z);z[take]=zz[take]
   gg=g+rnorm(1,0,1.6/sqrt(k));take=log(runif(1))<colSums(ll(z,gg)-ll(z,g))+lp(gg-log(slab))-lp(g-log(slab));g[take]=gg[take]}
  e$z=z;e$g=g
  prec=sweep(sweep(exp(-2*z),2,exp(-2*g),"*"),2,1/slab^2,"+")
  # Normal deviations around the calendar means with IG(2, 1/16) variance per term.
  h=rgamma(d-1L,2+k/2,rate=1/16+colSums(dev[,-1,drop=FALSE]^2)/2)
  prec=cbind(prec,matrix(rep(h,each=k),k))
  res=ystar-offset-H[,,1]*c(beta)+c(U%*%e$b)
  precb=crossprod(U,U*rowSums(omega))+diag(pr)
  if(with_recent){
   res=res+R*e$rho
   ax=crossprod(U,rowSums(omega*R))
   precb=rbind(cbind(precb,ax),c(ax,1+sum(omega*R*R)))
   znew=draw(precb,c(crossprod(U,rowSums(omega*res))+pr*prior,sum(omega*res*R)),c(e$b,e$rho),pcn_step)
   b=znew[1:d];rho=znew[d+1]
  }else b=draw(precb,crossprod(U,rowSums(omega*res))+pr*prior,e$b,pcn_step)
  off=offset+c(U%*%(b-e$b));if(with_recent)off=off+R*(rho-e$rho)
  ac=accept(Y,H,off,beta,discount,ref,cfg);proposed=1L
  if(ac$accepted){n=1L;a=sweep(dev,2,b,"+");offset=off;ref=ac$ref;e$b=b;if(with_recent)e$rho=rho}
  B=current$B;L=current$L;H2=H;off=offset;cand=a
  fixed=matrix(0,nrow(U),k)
  if(with_recent)fixed=fixed+R*e$rho
  yadj=ystar-fixed
  U1=U[,allow,drop=FALSE]
  for(i in seq_len(k)){
   j=ids0[[i]];V=X[,pairs$source[j],drop=FALSE];D=cbind(U1,V,V*c(beta));w=omega[,i]
   prec0=c(prec[i,],1/prior_var[j],1/(cfg$dynamic_loading_scale^2*prior_var[j]))
   rhs=crossprod(D,w*yadj[,i]);rhs[1:p]=rhs[1:p]+prec[i,]*e$b[allow]
   b=draw(crossprod(D,D*w)+diag(prec0),rhs,c(a[i,allow],B[j],L[j,1]),pcn_step)
   cand[i,allow]=b[1:p];B[j]=b[p+seq_along(j)];L[j,1]=b[p+length(j)+seq_along(j)]
   off[,i]=fixed[,i]+U1%*%cand[i,allow]+V%*%B[j];H2[,i,1]=V%*%L[j,1]}
  for(idx in blocks){
   hc=H;oc=offset;hc[,idx,1]=H2[,idx,1];oc[,idx]=off[,idx]
   ac=accept(Y,hc,oc,beta,discount,ref,cfg);proposed=proposed+1L
   if(ac$accepted){j=unlist(ids0[idx],use.names=FALSE);n=n+1L;H=hc;offset=oc;ref=ac$ref;a[idx,]=cand[idx,];current$B[j]=B[j];current$L[j,1]=L[j,1]}}
  current$alpha=a[,1];current$gamma=a[,-1,drop=FALSE]
  if(with_recent)current$gamma=cbind(current$gamma,e$rho)
  it=parent.frame()$iter
  if(it%%100==0||it==1L||it==cfg$n_iter){
   stopifnot(max(abs(offset-env$baseline_general(current$alpha,current$gamma,Q)-bdynets:::static_network(X,pairs,current$B,k=k)))<1e-7,
    max(abs(H[,,1]-bdynets:::static_network(X,pairs,current$L[,1],k=k)))<1e-7)}
  e$trace[it,]=c(e$b,e$rho,apply(a,2,sd))
  if(it==cfg$n_iter)atomic(e$trace,file.path(dest,paste0("trace-",parent.frame()$chain_id,".rds")))
  c(current,list(reference=ref,accepted=n,proposed=proposed,H=H,offset=offset))
 }
 if(!with_recent)env$baseline_general=bdynets:::baseline_general
 f=env$fit_general_chain
 ex=as.list(body(f));ix=which(vapply(ex,function(z)startsWith(deparse(z)[1],"if (!is.null(previous))"),logical(1)))
 stopifnot(length(ix)==1L)
 body(f)=as.call(append(ex,list(quote(extra<-newstate(cfg$n_iter)),quote(if(checkpointing)state_names<-c(state_names,"extra"))),after=ix-1L))
 env$fit_general_chain=f
 env
}
