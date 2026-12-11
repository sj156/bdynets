root <- "D:/research/work/BDCN/divvy simulation"
out <- file.path(root,"results/eda_crime_gls_pilot_20261211")
.libPaths(c(file.path(root,c(".R-library-bdynets","runtime/study2-graph-laplace-20261201/library",
  "runtime/R-library-posterior-20261114","runtime/study4-four-metrics-20261204/library",".R-library-tests")),.libPaths()))
if(dir.exists(out))stopifnot("--refresh" %in% commandArgs(trailingOnly=TRUE))
dir.create(out,showWarnings=FALSE);dir.create(file.path(out,"figures"),showWarnings=FALSE);dir.create(file.path(out,"tables"),showWarnings=FALSE);dir.create(file.path(out,"code"),showWarnings=FALSE)
input <- readRDS(file.path(root,"results/gls_pilot_benchmarks_20261211/input.rds"))
large <- readRDS(file.path(root,"results/pnar_crime_lag3_long_20261211/prepared_input.rds"))
e <- new.env();rawfile <- file.path(root,"results/pnar_crime_pilot_20261211/data/crime.rda")
wfile <- file.path(root,"results/pnar_crime_pilot_20261211/data/crime_W.rda")
load(rawfile,e);load(wfile,e);allY <- as.matrix(e$crime);allW <- as.matrix(e$crime_W)
stopifnot(identical(dim(allY),c(72L,552L)),all(is.finite(allY)),all(allY>=0),all(allY==floor(allY)))
ids <- input$original_indices;Y <- allY[,ids,drop=FALSE];colnames(Y) <- input$graph$edges$name
stopifnot(identical(unname(Y[13:72,]),unname(input$Y)),identical(unname(Y[1:12,]),unname(input$pre_history)))
dates <- seq(as.Date("2010-01-01"),by="month",length.out=72);years <- as.integer(format(dates,"%Y"));months <- as.integer(format(dates,"%m"))
period <- ifelse(years==2010,"history",ifelse(years<=2013,"train",ifelse(years==2014,"validation","test")))
tr <- which(period=="train");A <- (allW!=0|t(allW)!=0)*1;diag(A) <- 0
A12 <- input$graph$A;W12 <- input$graph$W;K <- ncol(Y)
stopifnot(identical(unname(A12),unname(A[ids,ids])))
write <- function(x,name)write.csv(x,file.path(out,"tables",paste0(name,".csv")),row.names=FALSE)
safe_cor <- function(x,y,method="pearson")if(sd(x)>1e-10&&sd(y)>1e-10)cor(x,y,method=method) else NA_real_
summarize <- function(mat,rows) {
  v <- as.numeric(mat[rows,,drop=FALSE]);m <- mean(v)
  data.frame(months=length(rows),regions=ncol(mat),cells=length(v),total=sum(v),mean=m,
    median=median(v),zero_fraction=mean(v==0),variance=var(v),variance_mean_ratio=if(m>0)var(v)/m else NA,
    max=max(v),positive_cells=sum(v>0))
}
scopes <- list(pilot12=ids,panel144=large$original_indices,full552=seq_len(552))
scope_stats <- do.call(rbind,lapply(names(scopes),function(scope)do.call(rbind,lapply(c("history","train","validation","test"),function(p){
  cbind(scope=scope,period=p,summarize(allY[,scopes[[scope]],drop=FALSE],which(period==p)))
}))))
write(scope_stats,"scope_period_summary")
annual <- do.call(rbind,lapply(2010:2015,function(y)cbind(year=y,summarize(Y,which(years==y)))))
write(annual,"annual_summary")
region <- do.call(rbind,lapply(seq_len(K),function(j){
  v <- Y[tr,j];mean_tr <- mean(v)
  data.frame(region=colnames(Y)[j],original_index=ids[j],training_mean=mean_tr,training_variance=var(v),
    training_Fano=var(v)/mean_tr,training_zero_fraction=mean(v==0),training_poisson_zero=exp(-mean_tr),
    training_positive_months=sum(v>0),validation_mean=mean(Y[period=="validation",j]),
    test_mean=mean(Y[period=="test",j]),test_zero_fraction=mean(Y[period=="test",j]==0),
    test_train_rate_ratio=mean(Y[period=="test",j])/mean_tr,
    full_degree=sum(A[ids[j],]),within_pilot_degree=sum(A12[j,]))
}))
write(region,"region_summary")
monthly <- data.frame(date=dates,year=years,month=months,period=period,total=rowSums(Y),
  mean=rowMeans(Y),zero_fraction=rowMeans(Y==0))
write(monthly,"monthly_totals")
long <- data.frame(date=rep(dates,K),year=rep(years,K),month=rep(months,K),period=rep(period,K),
  region=rep(colnames(Y),each=72),count=as.vector(Y))
write(long,"counts_long")
season <- do.call(rbind,lapply(1:12,function(m){
  rows <- which(months==m&period=="train")
  data.frame(month=m,training_mean=mean(Y[rows,]),training_total=sum(Y[rows,]),
    yearly_total_min=min(rowSums(Y[rows,,drop=FALSE])),yearly_total_max=max(rowSums(Y[rows,,drop=FALSE])))
}))
write(season,"training_calendar_month")
Q <- input$covariates[input$split$train,,drop=FALSE];Z <- cbind(intercept=1,Q)
response <- log1p(Y[tr,,drop=FALSE]);residual <- lm.fit(Z,response)$residuals
lags <- c(1L,3L,12L)
lag_raw <- lapply(lags,function(h)log1p(Y[tr-h,,drop=FALSE]))
lag_res <- lapply(lag_raw,function(z)lm.fit(Z,z)$residuals)
lag_rows <- list()
for(h in seq_along(lags))for(p in seq_len(nrow(input$pairs))) {
  target <- input$pairs$target[p];source <- input$pairs$source[p]
  lag_rows[[length(lag_rows)+1L]] <- data.frame(lag=lags[h],source=colnames(Y)[source],target=colnames(Y)[target],
    pair_class=input$pairs$pair_class[p],months=length(tr),
    pearson_raw=safe_cor(response[,target],lag_raw[[h]][,source]),
    spearman_raw=safe_cor(response[,target],lag_raw[[h]][,source],"spearman"),
    partial_after_calendar=safe_cor(residual[,target],lag_res[[h]][,source]))
}
lag_table <- do.call(rbind,lag_rows);write(lag_table,"training_lag_associations")
lag_summary <- do.call(rbind,lapply(lags,function(h)do.call(rbind,lapply(c("self","one-hop"),function(cl){
  d <- lag_table[lag_table$lag==h&lag_table$pair_class==cl,]
  data.frame(lag=h,pair_class=cl,terms=nrow(d),median_raw=median(d$pearson_raw,na.rm=TRUE),
    median_adjusted=median(d$partial_after_calendar,na.rm=TRUE),
    median_abs_adjusted=median(abs(d$partial_after_calendar),na.rm=TRUE),
    min_adjusted=min(d$partial_after_calendar,na.rm=TRUE),max_adjusted=max(d$partial_after_calendar,na.rm=TRUE))
}))))
write(lag_summary,"training_lag_summary")
feature_cor <- do.call(rbind,lapply(seq_len(K),function(j)do.call(rbind,lapply(list(c(1,2),c(1,3),c(2,3)),function(h){
  data.frame(region=colnames(Y)[j],lag_pair=paste(lags[h],collapse=" vs "),
    correlation=safe_cor(lag_raw[[h[1]]][,j],lag_raw[[h[2]]][,j]))
}))))
write(feature_cor,"lag_feature_correlations")
fitpath <- file.path(root,"results/gls_lags_1_3_12_chi5_discount050_099_20261211/fit.rds")
fit <- readRDS(fitpath)
design <- do.call(rbind,lapply(seq_len(K),function(j){
  pp <- which(fit$pairs$target==j);D <- cbind(Z,fit$X[fit$train_rows,fit$pairs$source[pp],drop=FALSE])
  singular <- svd(D,nu=0,nv=0)$d
  data.frame(region=colnames(Y)[j],training_months=36,positive_months=sum(Y[tr,j]>0),
    static_design_columns=ncol(D),rank=qr(D,tol=1e-9)$rank,
    condition_number=if(min(singular)>1e-12)max(singular)/min(singular) else Inf)
}))
write(design,"training_design_rank")
raw_cor <- cor(response);res_cor <- cor(residual)
pairs <- which(upper.tri(A12),arr.ind=TRUE)
spatial_pairs <- data.frame(region_i=colnames(Y)[pairs[,1]],region_j=colnames(Y)[pairs[,2]],
  neighbor=A12[pairs]>0,raw_correlation=raw_cor[pairs],calendar_adjusted_correlation=res_cor[pairs])
write(spatial_pairs,"contemporaneous_spatial_correlations")
moran <- function(v) {
  z <- v-mean(v);den <- sum(z^2)
  if(den<1e-10)return(NA_real_)
  K/sum(W12)*as.numeric(crossprod(z,W12%*%z))/den
}
spatial_time <- data.frame(date=dates[tr],raw_logcount_Moran=apply(response,1,moran),
  calendar_adjusted_Moran=apply(residual,1,moran))
write(spatial_time,"training_spatial_Moran")
cols <- c(pilot12="#0072B2",panel144="#E69F00",full552="#009E73")
png(file.path(out,"figures/overview.png"),width=2100,height=1450,res=150)
par(mfrow=c(2,2),mar=c(4,4,3,1))
rates <- sapply(scopes,function(idx)sapply(2010:2015,function(y)mean(allY[years==y,idx,drop=FALSE])))
matplot(2010:2015,rates,type="b",pch=1:3,lty=1,col=cols,ylab="Mean count per area-month",xlab="Year",main="Pilot versus larger panels")
legend("topright",legend=names(scopes),col=cols,pch=1:3,lty=1,bty="n")
plot(dates,rowSums(Y),type="l",xlab="Month",ylab="Total count, 12 areas",main="Observed pilot counts")
abline(v=as.Date(c("2011-01-01","2014-01-01","2015-01-01")),lty=2,col="gray50")
dist <- sapply(c("train","validation","test"),function(p){
  v <- Y[period==p,,drop=FALSE];as.numeric(table(factor(pmin(v,3),levels=0:3)))/length(v)
})
barplot(t(dist),beside=TRUE,names.arg=c("0","1","2","3+"),col=c("#0072B2","#E69F00","#009E73"),
  ylab="Fraction of area-month cells",xlab="Observed count",main="Count distribution by period",legend.text=c("train","validation","test"),args.legend=list(x="topright",bty="n"))
plot(region$training_poisson_zero,region$training_zero_fraction,xlim=c(0,1),ylim=c(0,1),pch=19,col="#0072B2",
  xlab="exp(-training mean)",ylab="Observed training zero fraction",main="Zeros versus a constant-rate Poisson")
abline(0,1,lty=2,col="gray50")
dev.off()
png(file.path(out,"figures/region_series.png"),width=2400,height=1900,res=150)
par(mfrow=c(4,3),mar=c(3,3,2,1))
for(j in seq_len(K)) {
  plot(dates,Y[,j],type="n",ylim=c(0,max(Y)),xlab="",ylab="Count",main=colnames(Y)[j])
  u <- par("usr");rect(as.Date("2010-01-01"),u[3],as.Date("2011-01-01"),u[4],col="#EEEEEE",border=NA)
  rect(as.Date("2014-01-01"),u[3],as.Date("2015-01-01"),u[4],col="#FFF0CD",border=NA)
  rect(as.Date("2015-01-01"),u[3],as.Date("2016-01-01"),u[4],col="#DDEEF8",border=NA)
  lines(dates,Y[,j],col="gray40");points(dates,Y[,j],pch=16,cex=.35)
  lines(dates,stats::filter(Y[,j],rep(1/6,6),sides=1),col="#0072B2",lwd=2)
}
dev.off()
png(file.path(out,"figures/lag_dependence.png"),width=2100,height=1450,res=150)
par(mfrow=c(2,2),mar=c(5,4,3,1))
for(cl in c("self","one-hop")) {
  groups <- unlist(lapply(lags,function(h){d <- lag_table[lag_table$lag==h&lag_table$pair_class==cl,];
    setNames(list(d$pearson_raw,d$partial_after_calendar),paste(h,c("raw","adjusted")))}),recursive=FALSE)
  boxplot(groups,col=rep(c("#BFDDF0","#0072B2"),3),ylim=c(-1,1),ylab="Correlation",main=paste("Training lag association:",cl),las=2)
  abline(h=0,lty=2,col="gray50")
}
boxplot(correlation~lag_pair,data=feature_cor,col="#56B4E9",ylim=c(-1,1),ylab="Predictor correlation",xlab="",main="Correlation between lag features")
abline(h=0,lty=2,col="gray50")
barplot(rbind(design$positive_months,design$static_design_columns),beside=TRUE,names.arg=sub("area_","",design$region),
  col=c("#009E73","#E69F00"),ylab="Number",main="Nonzero outcomes and design size",legend.text=c("Positive months","Static design columns"),args.legend=list(x="topleft",bty="n",cex=.8))
abline(h=36,lty=2,col="gray50")
dev.off()
png(file.path(out,"figures/spatial_structure.png"),width=2100,height=1450,res=150)
par(mfrow=c(2,2),mar=c(7,5,3,2))
angle <- seq(0,2*pi,length.out=K+1)[-(K+1)];xx <- cos(angle);yy <- sin(angle)
plot(xx,yy,type="n",xlim=c(-1.4,1.4),ylim=c(-1.4,1.4),axes=FALSE,xlab="",ylab="",main="Pilot graph (schematic, not a map)",asp=1)
for(p in seq_len(nrow(pairs)))if(A12[pairs[p,1],pairs[p,2]]>0)segments(xx[pairs[p,1]],yy[pairs[p,1]],xx[pairs[p,2]],yy[pairs[p,2]],col="gray70")
points(xx,yy,pch=21,bg="#56B4E9",cex=1.3+2*sqrt(region$training_mean/max(region$training_mean)))
text(1.23*xx,1.23*yy,labels=sub("area_","",colnames(Y)),cex=.8)
image(seq_len(K),seq_len(K),res_cor,zlim=c(-1,1),col=colorRampPalette(c("#B2182B","white","#2166AC"))(101),axes=FALSE,
  xlab="Region",ylab="Region",main="Calendar-adjusted contemporaneous correlations")
axis(1,at=1:K,labels=sub("area_","",colnames(Y)),las=2,cex.axis=.7);axis(2,at=1:K,labels=sub("area_","",colnames(Y)),las=2,cex.axis=.7)
edge <- which(A12>0,arr.ind=TRUE);points(edge,pch=4,cex=.7)
boxplot(list("Neighbor\nraw"=spatial_pairs$raw_correlation[spatial_pairs$neighbor],
  "Other\nraw"=spatial_pairs$raw_correlation[!spatial_pairs$neighbor],
  "Neighbor\nadjusted"=spatial_pairs$calendar_adjusted_correlation[spatial_pairs$neighbor],
  "Other\nadjusted"=spatial_pairs$calendar_adjusted_correlation[!spatial_pairs$neighbor]),las=1,col=c("#BFDDF0","#DDDDDD","#0072B2","#AAAAAA"),
  ylim=c(-1,1),ylab="Correlation",main="Neighbor and non-neighbor pairs")
abline(h=0,lty=2,col="gray50")
matplot(dates[tr],spatial_time[,2:3],type="l",lty=1,col=c("#E69F00","#0072B2"),xlab="Training month",ylab="Moran I",main="Monthly spatial association")
abline(h=-1/(K-1),lty=2,col="gray40");legend("topright",legend=c("raw log-counts","calendar-adjusted","random-label E[I] = -1/11"),col=c("#E69F00","#0072B2","gray40"),lty=c(1,1,2),bty="n",cex=.7)
dev.off()
png(file.path(out,"figures/trend_and_seasonality.png"),width=2100,height=1450,res=150)
par(mfrow=c(2,2),mar=c(5,4,3,1))
heat <- matrix(rowSums(Y),12,6)
image(1:12,2010:2015,heat,col=colorRampPalette(c("white","#56B4E9","#003B70"))(30),xlab="Calendar month",ylab="Year",main="Pilot monthly totals",axes=FALSE)
axis(1,1:12);axis(2,2010:2015,las=2)
matplot(cbind(region$training_mean,region$validation_mean,region$test_mean),type="b",pch=1:3,lty=1,
  col=c("#0072B2","#E69F00","#009E73"),xaxt="n",xlab="Region",ylab="Mean count per month",main="Rates by chronological period")
axis(1,1:K,labels=sub("area_","",region$region),las=2,cex.axis=.75)
legend("topright",legend=c("2011-13","2014","2015"),col=c("#0072B2","#E69F00","#009E73"),pch=1:3,lty=1,bty="n",cex=.8)
plot(region$training_mean,region$training_variance,pch=19,col="#0072B2",xlab="Training mean",ylab="Training variance",main="Within-area dispersion (descriptive)")
abline(0,1,lty=2,col="gray50")
season_year <- sapply(2011:2013,function(y){v<-rowSums(Y[years==y,,drop=FALSE]);v/mean(v)})
matplot(1:12,season_year,type="b",pch=1:3,lty=1,col=c("#0072B2","#E69F00","#009E73"),
  xlab="Calendar month",ylab="Monthly total / yearly monthly mean",main="Seasonal shape across 3 training years")
legend("topright",legend=2011:2013,col=c("#0072B2","#E69F00","#009E73"),pch=1:3,lty=1,bty="n",cex=.8)
dev.off()
model_context <- read.csv(file.path(root,"results/gls_pilot_benchmarks_20261211/forecast_bias_diagnostics.csv"))
newfc <- readRDS(file.path(root,"results/gls_lags_1_3_12_chi5_discount050_099_20261211/test_forecasts.rds"))
new_context <- do.call(rbind,lapply(names(newfc),function(nm)data.frame(model=paste0(nm," discount .50-.99"),
  observed_mean=mean(input$Y[input$split$test,]),prediction_mean=mean(newfc[[nm]]$mean),max_prediction=max(newfc[[nm]]$mean))))
write(new_context,"wide_discount_prediction_context")
jsonlite::write_json(list(data_rows=72L,full_regions=552L,pilot_regions=K,missing=sum(is.na(allY)),
  noninteger=sum(allY!=floor(allY)),negative=sum(allY<0),duplicate_pilot_ids=anyDuplicated(ids),
  pilot_max_count=max(Y),training_cells=length(tr)*K,
  training_mean=mean(Y[tr,]),test_mean=mean(Y[period=="test",]),
  test_train_rate_ratio=mean(Y[period=="test",])/mean(Y[tr,]),
  regions_with_declining_test_rate=sum(region$test_mean<region$training_mean),
  training_zero_fraction=mean(Y[tr,]==0),test_zero_fraction=mean(Y[period=="test",]==0),
  training_median_Fano=median(region$training_Fano),
  graph_undirected_edges=sum(A12)/2,graph_boundary_regions=sum(region$full_degree>region$within_pilot_degree),
  graph_neighbor_incidence_retained=sum(region$within_pilot_degree)/sum(region$full_degree),
  full_training_mean=mean(allY[tr,]),pilot_training_percentile_of_full_region_means=mean(colMeans(allY[tr,])<=mean(Y[tr,])),
  static_design_columns_range=range(design$static_design_columns),static_rank_deficient=sum(design$rank<design$static_design_columns),
  positive_training_months_range=range(design$positive_months),
  median_neighbor_adjusted_correlation=median(spatial_pairs$calendar_adjusted_correlation[spatial_pairs$neighbor]),
  median_non_neighbor_adjusted_correlation=median(spatial_pairs$calendar_adjusted_correlation[!spatial_pairs$neighbor]),
  mean_raw_Moran=mean(spatial_time$raw_logcount_Moran,na.rm=TRUE),mean_adjusted_Moran=mean(spatial_time$calendar_adjusted_Moran,na.rm=TRUE),
  source_md5=as.list(tools::md5sum(c(rawfile,wfile))),selection="Graph BFS subgraph; not a random sample of Chicago areas",
  association_note="Lag and spatial associations use 36 training months. OLS residualization removes region-specific linear trend and annual sin/cos; no causal or significance claim."),
  file.path(out,"summary.json"),auto_unbox=TRUE,pretty=TRUE,digits=12)
saveRDS(list(input=input,panel=Y,dates=dates,period=period),file.path(out,"eda_data.rds"))
writeLines("COMPLETE",file.path(out,"R_COMPLETE"));cat("EDA TABLES AND FIGURES COMPLETE\n")
print(annual);print(lag_summary);print(region[,c("region","training_mean","test_mean","training_positive_months")])
