# Run from the bay-area directory. Optional argument is the PeMS Data root.
library(data.table)
setDTthreads(2)
p=readRDS("network225.rds")
s=fread("nodes.csv")
z=fread("zero-runs.csv")
h=fread("history.csv")
e=fread("edges.csv")
m=fread("crosswalk.csv")
flags=z[intervals>=4 & reference_median>=100 & nearby_pct_positive>=90]
stopifnot(nrow(m)==919,sum(m$included)==813,sum(m$chosen)==651,
 sum(m$chosen & m$component==1,na.rm=TRUE)==232,
 nrow(flags)==9,sum(flags$intervals)==319,sum(z$intervals)==337,
 setequal(flags$station_id,fread("excluded.csv")$station_id),
 setequal(s$station_id,setdiff(m[chosen==TRUE & component==1,station_id],flags$station_id)),
 identical(s$section,p$unit_ids),identical(dim(p$values),c(960L,225L)),
 all(p$values>=0 & p$values==floor(p$values)),sum(p$values==0)==18,
 sum(p$values[481:960,]==0)==14,all(colSums(p$values==0)==s$zeros),
 nrow(h)==108000,sum(h$observed<100)==2132,all(is.finite(h$count)),sum(h$count==0)==245,
 nrow(e)==252,!anyDuplicated(e,by=c("from","to")),
 all(e$from==p$network$edges$from),all(e$to==p$network$edges$to),
 all(e$from%in%s$section),all(e$to%in%s$section),all(e$from!=e$to),sum(!is.na(e$through))==7)
A=diag(TRUE,nrow(s))
A[cbind(match(e$from,s$section),match(e$to,s$section))]=TRUE
for(k in seq_len(nrow(A)))A=A|outer(A[,k],A[k,],"&")
stopifnot(max(rowSums(A&t(A)))==40,sum(A)-nrow(s)==19994)
args=commandArgs(TRUE)
if(length(args)){
 ids=s$station_id
 for(i in c(2:6,9:13,16:20)){
  f=file.path(args[1],sprintf("raw_data/5min/D04/2026/2026_03/d04_text_station_5min_2026_03_%02d.txt.gz",i))
  a=fread(cmd=paste("gzip -dc",shQuote(f)),select=c(1,2,9,10),header=FALSE,fill=52)[V2%in%ids]
  a[,k:=match(V2,ids)];setorder(a,k,V1)
  t=format(as.POSIXct(sprintf("2026-03-%02d",i),tz="UTC")+300*(0:287),"%m/%d/%Y %H:%M:%S",tz="UTC")
  stopifnot(nrow(a)==288*225,all(a$V1==rep(t,225)),all(a$k==rep(1:225,each=288)))
  counts=matrix(colSums(matrix(a$V10,3)),96)
  if(i<9){
   v=h[time%in%t];v[,k:=match(station,ids)];setorder(v,k,time)
   stopifnot(all(v$count==as.vector(counts)),max(abs(v$observed-colMeans(matrix(a$V9,3))))<1e-8)
  }else{
   ix=which(format(p$time,"%d",tz="UTC")==sprintf("%02d",i))
   stopifnot(length(ix)==96,all(a$V9==100),all(p$values[ix,]==counts))
  }
 }
}
cat("Verified Bay Area counts, history, selection and directed reachability.\n")
