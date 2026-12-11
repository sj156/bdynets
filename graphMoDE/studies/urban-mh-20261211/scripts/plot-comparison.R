# Read published summaries only. No fitting, random draws or chain selection.
args <- commandArgs(TRUE);stopifnot(length(args)==2L)
study <- normalizePath(args[1]);out <- args[2]
if(!dir.exists(out)) stopifnot(dir.create(out,recursive=TRUE))
methods <- c('old_graph','new_graph','old_mode','new_mode')
names_en <- c('Exp-W: original MH','Exp-W: complete-score MH','MoDE: original MH','MoDE: complete-score MH')
sites <- lapply(methods,function(m)read.csv(file.path(study,'results',m,'sites.csv')))
pos <- read.csv(file.path(study,'data/sites.csv'));truth <- sites[[1]]$group
metrics <- read.csv(file.path(study,'results/comparison.csv'))
stopifnot(identical(metrics$method,methods),all(vapply(sites,function(s)identical(s$group,truth),logical(1))))
palette <- c('#5b95b2','#deb75a','#83aa73','#b795b8','#de927f')
extras <- c('#c7cdd1','#b8ada3','#a7c4c1','#cac5dc','#a7adbe')
colors <- function(z) {
 tab <- table(factor(truth,1:5),factor(z,1:10))
 matched <- as.integer(clue::solve_LSAP(tab,maximum=TRUE))
 ans <- character(10);ans[matched] <- palette;ans[-matched] <- extras;ans
}
plot_map <- function(z,col,title,subtitle) {
 plot.new();plot.window(xlim=c(0,10),ylim=c(0,10),asp=1)
 rect(pos$x_km-.5,pos$y_km-.5,pos$x_km+.5,pos$y_km+.5,col=col[z],border='white',lwd=.65)
 text(pos$x_km,pos$y_km,z,cex=.80,col='#172635')
 title(main=title,cex.main=1.03,line=2.5)
 mtext(subtitle,side=3,line=.8,cex=.8)
}
comparison <- function() {
 layout(matrix(c(1,2,3,1,4,5),2,3,byrow=TRUE),widths=c(1,1,1))
 par(mar=c(1,.1,3.7,.1),oma=c(4,0,2,0),family='sans',xpd=NA)
 plot_map(truth,palette,'Generating groups','Five types; 20 sites per type')
 for(i in 1:4) plot_map(sites[[i]]$pooled_Dahl,colors(sites[[i]]$pooled_Dahl),names_en[i],
  sprintf('%d groups | ARI %.3f | Office %s',metrics$occupied[i],metrics$ARI[i],metrics$office_split[i]))
 mtext('Original data and models: allocation proposal comparison',side=3,outer=TRUE,line=.3,font=2,cex=1.15)
 mtext('4 chains x 4000 sweeps; pooled Dahl partition from iterations 2001-4000.',side=1,outer=TRUE,line=.1,cex=.8)
 mtext('1 Residential   2 Office   3 Commuting   4 Steady   5 Retail / leisure',side=1,outer=TRUE,line=1.3,cex=.8)
 mtext('Numbers are local component IDs. Five colors are matched one-to-one; no post-fit merging.',side=1,outer=TRUE,line=2.5,cex=.72)
}
pdf(file.path(out,'urban-four-fit-comparison.pdf'),width=11.5,height=7.5,family='Helvetica',useDingbats=FALSE);comparison();invisible(dev.off())
ragg::agg_png(file.path(out,'urban-four-fit-comparison.png'),width=3000,height=1957,res=260);comparison();invisible(dev.off())
traces <- lapply(methods,function(m)read.csv(gzfile(file.path(study,'results',m,'traces.csv.gz'))))
mixing <- function() {
 par(mfrow=c(2,4),mar=c(3.3,3.3,2.6,1),oma=c(2,0,2,0),mgp=c(2,.5,0),family='sans')
 cc <- c('#2166ac','#d73027','#238b45','#762a83')
 for(v in c('ARI','occupied'))for(i in 1:4) {
  plot(NA,xlim=c(1,4000),ylim=if(v=='ARI')c(0,1)else c(4.5,10.5),xlab='MCMC iteration',ylab=if(v=='ARI')'ARI (evaluation)'else'Occupied classes',main=names_en[i],cex.main=.9)
  for(ch in 1:4) {d<-traces[[i]][traces[[i]]$chain==ch,];lines(d$iteration,d[[v]],col=cc[ch],lwd=.8)}
  abline(v=2000,lty=2,col='gray40');if(v=='occupied')abline(h=5,lty=3,col='gray60')
 }
 mtext('All four chains: allocation summaries',side=3,outer=TRUE,line=.3,font=2)
 mtext('Blue: chain 1   Red: chain 2   Green: chain 3   Purple: chain 4. Dashed vertical line: end of warmup.',side=1,outer=TRUE,line=.2,cex=.8)
}
pdf(file.path(out,'allocation-traces.pdf'),width=12,height=6.5,family='Helvetica',useDingbats=FALSE);mixing();invisible(dev.off())
ragg::agg_png(file.path(out,'allocation-traces.png'),width=2600,height=1408,res=216);mixing();invisible(dev.off())
