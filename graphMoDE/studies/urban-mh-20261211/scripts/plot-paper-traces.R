# Read a previously extracted cache; no sampling or statistical diagnostics.
args<-commandArgs(TRUE);stopifnot(length(args)==3L)
study<-normalizePath(args[1]);data<-readRDS(args[2]);out<-args[3]
if(!dir.exists(out))stopifnot(dir.create(out,recursive=TRUE))
source(file.path(study,'../../../bdynets/R/gmde-urban-parameter-traces.R'))
for(arm in c('graph','mode')) {
 pdf(file.path(out,paste0(arm,'-theta-k1-preview.pdf')),width=8,height=7.5,family='Helvetica',useDingbats=FALSE)
 par(mfrow=c(3,2),mar=c(3.3,3.3,2,1),oma=c(3,0,3,0),mgp=c(2,.55,0),family='sans',cex=.9)
 for(tt in 1:3)for(j in 1:2).gmde_urban_trace_panel(data[[arm]]$theta[[1]][,,tt,j],2001:4000,sprintf('t=%d: %s',data$times[tt],c('Intercept','Current-time coefficient')[j]))
 mtext(paste(if(arm=='graph')'graphMoDE (Exp-W)'else'MoDE',': theta (k=1)'),side=3,outer=TRUE,line=.7,font=2,cex=1.1)
 .gmde_urban_trace_legend('Original component labels; times 1,84,168; retained draws only.')
 invisible(dev.off())
}
pdf(file.path(out,'graph-spatial-k1-preview.pdf'),width=8,height=8,family='Helvetica',useDingbats=FALSE)
par(mfrow=c(3,2),mar=c(3.3,3.3,2,1),oma=c(3,0,3,0),mgp=c(2,.55,0),family='sans',cex=.9)
for(j in 1:5) {
 id<-data$sites[j];pos<-data$positions[id,]
 .gmde_urban_trace_panel(data$graph$field[,,j,1],2001:4000,sprintf('Site %d: (%.1f, %.1f)',id,pos$x_km,pos$y_km))
}
plot.new();plot.window(xlim=c(0,10),ylim=c(0,10),asp=1)
abline(v=0:10,h=0:10,col='#dddddd',lwd=.5)
pos<-data$positions[data$sites,];points(pos$x_km,pos$y_km,pch=21,bg='#344e64',cex=1.2)
text(pos$x_km,pos$y_km,pos$site_id,pos=ifelse(pos$x_km<5,4,2),cex=.9)
title('Four corners and center',cex.main=1)
mtext('graphMoDE (Exp-W): phi (k=1)',side=3,outer=TRUE,line=.7,font=2,cex=1.1)
.gmde_urban_trace_legend('Iterations 2001-4000; sites selected by geometry.')
invisible(dev.off())
