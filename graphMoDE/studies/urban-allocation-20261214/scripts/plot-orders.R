# Render the public version III and IV summaries. No fitting or new diagnostics.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
root <- normalizePath(args[1])
out <- args[2]
if (!dir.exists(out)) stopifnot(dir.create(out,recursive=TRUE))
read <- function(n) read.csv(file.path(root,"results",n))
arms <- c(graph="Exp-W",mode="MoDE")
ink <- "#153148"
cc <- c("#245BA6","#CD561A","#00805D","#8C4A94")
lab <- c("Residential","Office","Commuting","Steady","Retail")
start <- function(key,w,h){
    ragg::agg_png(file.path(out,paste0("v4-",key,".png")),width=w,height=h,units="in",res=200,background="white")
    par(family="sans",fg=ink,col.main=ink,col.axis=ink,las=1)
}
series <- function(v,m){
    file <- if(v=="V3") file.path("v3",m,"traces.csv.gz") else paste0("v4-",m,"-traces.csv.gz")
    read.csv(gzfile(file.path(root,"results",file)))
}
wide <- function(t,key){
    a <- t[order(t$chain,t$iteration),]
    z <- matrix(a[[key]],ncol=4)
    stopifnot(nrow(z) %in% c(2000,4000),all(is.finite(z)),all(a$chain==rep(1:4,each=nrow(z))))
    z
}
draw <- function(z,title,lim=NULL,warm=FALSE,center=FALSE,scale=1){
    x <- if(warm) 1:4000 else 2001:4000
    if(center) z <- z-mean(z)
    if(is.null(lim)) lim <- extendrange(z,f=.09)
    plot.new()
    plot.window(xlim=if(warm)c(0,4000) else c(2000,4000),ylim=lim,xaxs="i",yaxs="i")
    if(warm) rect(0,lim[1],2000,lim[2],col="#EDF2F6",border=NA)
    abline(h=pretty(lim,4),col="#DCE5E9",lwd=.65)
    if(warm) abline(v=2000,col="#72869A",lty=2)
    axis(1,at=if(warm) seq(0,4000,1000) else seq(2000,4000,500),cex.axis=.85*scale,col="#90A0A9")
    axis(2,at=pretty(lim,4),cex.axis=.85*scale,col="#90A0A9")
    for(j in 1:4) lines(x,z[,j],col=adjustcolor(cc[j],alpha.f=.82),lwd=.77)
    title(main=title,adj=0,cex.main=1.02*scale,line=.38)
}
legend4 <- function(){
    for(j in 1:4) mtext(paste("Chain",j),side=3,outer=TRUE,line=.5,at=.125+.25*(j-1),col=cc[j],font=2,cex=1)
}
cmp <- read("v4-model-comparison.csv")
limits <- range(unlist(lapply(names(arms),function(m) lapply(c("V3","V4"),function(v){
    t <- series(v,m)
    z <- t$loglik[t$iteration>2000]
    z-mean(z)
}))))
limits <- extendrange(limits,f=.065)
start("likelihood",10,6.15)
par(mfrow=c(2,2),mar=c(2.45,3.2,1.8,.95),oma=c(.1,.4,2,.5),mgp=c(1.3,.48,0),tcl=-.22,cex=1)
for(m in names(arms)) for(v in c("V3","V4")){
    tr <- series(v,m)
    z <- wide(tr[tr$iteration>2000,],"loglik")
    r <- cmp[cmp$model==arms[m]&cmp$version==v,]
    stopifnot(nrow(r)==1)
    draw(z,sprintf("%s   %s     /     R-hat %.3f",arms[m],if(v=="V3")"III" else "IV",r$rhat),limits,center=TRUE)
}
legend4()
invisible(dev.off())
start("traces",10,8.3)
par(mfrow=c(4,2),mar=c(2.3,3.1,1.8,1),oma=c(.1,.4,2,.5),mgp=c(1.3,.48,0),tcl=-.22,cex=1)
data <- lapply(names(arms),function(m) series("V4",m))
for(key in c("ARI","occupied","d7","loglik")) for(j in 1:2){
    z <- wide(data[[j]],key)
    desc <- switch(key,ARI="Adjusted Rand index",occupied="Occupied experts",d7="Discount for expert 7",loglik="Retained log likelihood (centered)")
    if(key=="loglik") z <- z[2001:4000,]
    draw(z,paste(arms[j],desc,sep="   /   "),switch(key,ARI=c(-.035,1.035),occupied=c(4.6,10.35),d7=c(.797,1.002),NULL),
         warm=key!="loglik",center=key=="loglik",scale=.98)
}
legend4()
invisible(dev.off())
g <- read.csv(gzfile(file.path(root,"results/v4-group-traces.csv.gz")))
d <- read("v4-group-diagnostics.csv")
start("groups",10,10.3)
par(mfrow=c(5,2),mar=c(2.2,3,1.75,1),oma=c(.1,.4,2,.5),mgp=c(1.3,.48,0),tcl=-.22,cex=1)
for(k in 1:5) for(m in arms){
    t <- g[g$version=="V4"&g$group==k&g$model==m,]
    r <- d[d$version=="V4"&d$group==k&d$model==m&d$variable=="loglik",]
    stopifnot(nrow(t)==8000,nrow(r)==1,length(unique(t$k))==1)
    draw(wide(t,"loglik"),sprintf("%s   /   %s   /   k = %d    R-hat %.3f",m,lab[k],t$k[1],r$rhat),center=TRUE,scale=.94)
}
legend4()
invisible(dev.off())
start("partitions",10,4.7)
fills <- c("#DEF0FC","#FBDDBD","#D0EBDE","#E6DDF4","#F9CFD2")
par(mfrow=c(1,2),mar=c(.12,.12,1.9,.12),oma=c(1.8,.12,.2,.12),cex=1)
for(m in names(arms)){
    site <- read(paste0("v4-",m,"-sites.csv"))
    plot.new()
    plot.window(xlim=c(0,10),ylim=c(0,10),asp=1,xaxs="i",yaxs="i")
    x <- (site$site_id-1)%%10
    y <- (site$site_id-1)%/%10
    rect(x,y,x+1,y+1,col=fills[site$group],border="white")
    text(x+.5,y+.5,site$pooled_Dahl,col=ink,cex=.99,font=2)
    mtext(paste0(arms[m],"    /    Version IV"),side=3,line=.3,font=2,cex=1)
}
for(k in 1:5) {
    j <- c(8,7,9,6,10)[k]
    mtext(paste0(lab[k]," (",j,")"),side=1,outer=TRUE,line=.26,at=.11+(k-1)*.195,cex=.91)
}
invisible(dev.off())
