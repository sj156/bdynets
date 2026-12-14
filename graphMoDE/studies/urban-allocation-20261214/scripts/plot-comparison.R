# Render published tables. No sampler or diagnostics are run.
args <- commandArgs(TRUE)
root <- normalizePath(args[1])
out <- if(length(args)>1) args[2] else file.path(root,"figures")
if(!dir.exists(out)) stopifnot(dir.create(out))
arm <- c(graph="Exp-W",mode="MoDE")
lab <- c(v1="I   Original",v2="II   Fixed paths",v3="III   Joint paths")
sourcefile <- function(v,m,f) file.path(root,"results",v,m,f)
ink <- "#183348"
cc <- c("#245BA6","#CD561A","#00805D","#8C4A94")
start <- function(name,w,h) {
    ragg::agg_png(file.path(out,paste0(name,".png")),width=w,height=h,units="in",res=220,background="white")
    par(family="sans",fg=ink,col.main=ink,col.axis=ink,las=1)
}
info <- read.csv(file.path(root,"results/comparison.csv"))
for (style in c("partitions","co-membership")) {
    start(style,10,7.3)
    par(mfrow=c(2,3),mar=c(.2,.2,2.4,.2),oma=c(1.5,.2,0,.2),cex=1)
    for (m in names(arm)) for (v in names(lab)){
        site <- read.csv(sourcefile(v,m,"sites.csv"))
        stopifnot(all(site$site_id==1:100))
        fit <- info[info$version==v & info$model==arm[m],]
        plot.new()
        plot.window(xlim=c(0,10),ylim=c(0,10),asp=1,xaxs="i",yaxs="i")
        if (style=="partitions"){
            fills <- c("#DEF0FC","#FBDDBD","#D0EBDE","#E6DDF4","#F9CFD2")
            x <- (site$site_id-1)%%10
            y <- (site$site_id-1)%/%10
            rect(x,y,x+1,y+1,col=fills[site$group],border="white")
            text(x+.5,y+.5,site$pooled_Dahl,col=ink,cex=.96,font=2)
            mtext(sprintf("ARI %.4f    /    %d groups",fit$ARI,fit$groups),side=3,line=.05,cex=.79)
        } else {
            P <- as.matrix(read.csv(sourcefile(v,m,"co-membership.csv"),header=FALSE))
            i <- order(site$group,site$site_id)
            image(seq(.05,9.95,.1),seq(.05,9.95,.1),P[i,i],add=TRUE,zlim=c(0,1),
                  col=colorRampPalette(c("#F4F7FA","#8BC2C9","#124466"))(128),useRaster=TRUE)
            abline(h=seq(2,8,2),v=seq(2,8,2),col="#8D9DAC",lwd=.6)
            axis(3,at=seq(1,9,2),labels=c("R","O","C","S","L"),tick=FALSE,line=-.75,cex.axis=.85)
            box(col="#B7C7CE")
        }
        mtext(paste(lab[v],arm[m],sep="   /   "),side=3,line=1.08,font=2,cex=.98,col=ink)
    }
    if(style=="partitions") {
        par(xpd=NA)
        legend(5.1,-.83,c("Residential","Office","Commuting","Steady","Retail"),horiz=TRUE,
               fill=fills,border=NA,text.col=ink,bty="n",xjust=1,yjust=.5,cex=.91)
    } else mtext("Both axes follow generating type and site ID.  Pale = 0     Teal = 0.5     Navy = 1",
               side=1,outer=TRUE,line=.22,cex=.88,col=ink)
    dev.off()
}
for(v in names(lab)){
    start(paste0(v,"-traces"),9.6,9.1)
    par(mfrow=c(4,2),mar=c(2.15,4.0,1.6,1),oma=c(1,.4,2.7,.4),mgp=c(1.3,.42,0),tcl=-.2,cex=1)
    tr <- lapply(names(arm),function(m)read.csv(gzfile(sourcefile(v,m,"traces.csv.gz"))))
    for(key in c("ARI","occupied","loglik","d2")) for(j in seq_along(arm)) {
        t <- tr[[j]]
        stopifnot(nrow(t)==16000,all(t$iteration==rep(1:4000,4)))
        y <- sapply(1:4,function(k)t[[key]][t$chain==k])
        retained <- key=="loglik"
        idx <- if(retained) 2001:4000 else 1:4000
        z <- y[idx,,drop=FALSE]
        ylim <- switch(key,ARI=c(0,1.035),occupied=c(4.6,10.35),d2=c(.797,1.002),range(z))
        if(retained) { z <- z/1000; ylim <- extendrange(z,f=.075) }
        ticks <- if(retained) seq(2000,4000,500) else seq(0,4000,1000)
        plot.new()
        plot.window(xlim=range(ticks),ylim=ylim,xaxs="i",yaxs="i")
        if(!retained)rect(0,ylim[1],2000,ylim[2],col="#F1F3F6",border=NA)
        abline(h=pretty(ylim,4),col="#DEE5EA",lwd=.55)
        axis(1,at=ticks,cex.axis=.8,col="#90A0A9")
        axis(2,at=if(key=="occupied")5:10 else pretty(ylim,4),cex.axis=.78,col="#90A0A9")
        for(k in 1:4)lines(idx,z[,k],col=adjustcolor(cc[k],alpha.f=if(key %in% c("ARI","occupied")) .88 else .73),
                         lwd=if(key %in% c("ARI","occupied"))1.35 else .61)
        if(!retained)abline(v=2000,col="#536874",lty=2)
        desc <- switch(key,ARI="Adjusted Rand index",occupied="Occupied experts",loglik="Log likelihood / 1,000  (retained)",d2="Discount for expert 2")
        title(paste(arm[j],desc,sep="    /    "),adj=0,cex.main=.93,line=.35)
    }
    mtext(lab[v],3,line=.95,adj=.025,outer=TRUE,font=2,col=ink,cex=1.13)
    for(k in 1:4)mtext(paste("Chain",k),3,line=.95,adj=.49+.155*(k-1),outer=TRUE,col=cc[k],font=2,cex=.91)
    mtext("MCMC sweep     /     Shading marks warmup through sweep 2,000. Overlapping traces may appear as a single line.",
          1,outer=TRUE,line=0,cex=.83,col=ink)
    dev.off()
}
