#!/usr/bin/env Rscript
# From any directory, Rscript path/to/tools/divvy-figure.R [panel.rds] [figure-directory]
# The script uses only the R distribution, writes a vector PDF and a CSV,
# and never loads or changes fitted model results.
suppressPackageStartupMessages(library(grid))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)>2L) stop("Expected at most two arguments: panel.rds and output directory")
script <- sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE)[1L])
script <- normalizePath(gsub("~+~", " ", script, fixed=TRUE),mustWork=TRUE)
root <- dirname(dirname(script))
input <- if (length(args)>0L) args[1] else file.path(root,"input","panel.rds")
output <- if (length(args)>1L) args[2] else file.path(root,"results","figures")
dir.create(output,recursive=TRUE,showWarnings=FALSE)
p <- readRDS(input)
ids <- c("CHI00450","CHI00533")
stations <- match(ids,p$sites$start_station_id)
stopifnot(!anyNA(stations),identical(rownames(p$Y),p$sites$start_station_id),
          isSymmetric(p$C),sum(p$C)==618L,p$C[stations[1],stations[2]]==1L)
# Exactly the same metric as the graph construction. Subtract the west
# and south limits to express both coordinates as distances in km.
xy <- cbind(82.8*p$sites$lon,111.2*p$sites$lat)
xy <- sweep(xy,2L,apply(xy,2L,min))
stopifnot(max(abs(as.matrix(dist(xy))-p$D))<1e-8)
ratio <- outer(p$sites$n,p$sites$n,"/")
pairs <- upper.tri(p$C) & ratio >= 1/1.2 & ratio <= 1.2
adj <- p$C[pairs]==1L
stopifnot(sum(adj)==136L,sum(!adj)==1841L)
# The same pairs enter both weeks. Each profile contains 24 means over five weekdays.
period <- function(day){
    dates <- as.character(as.Date(day)+0:4)
    ix <- which(substr(p$time,1,10) %in% dates)
    hours <- as.integer(substr(p$time[ix],12,13))
    stopifnot(identical(hours,rep(0:23,5)),identical(colnames(p$Y)[ix],p$time[ix]))
    profiles <- vapply(0:23,function(h)rowMeans(p$Y[,ix[hours==h]]),numeric(nrow(p$Y)))
    r <- cor(t(profiles))[pairs]
    stopifnot(all(is.finite(r)))
    am <- rowSums(p$Y[stations,ix[hours %in% 7:9]])
    total <- rowSums(p$Y[stations,ix])
    tab <- data.frame(first=dates[1],last=dates[5],edge_pairs=sum(adj),other_pairs=sum(!adj),
        edge_median=median(r[adj]),other_median=median(r[!adj]),id=ids,
        station=p$sites$name[stations],morning_07_10=am,departures=total,morning_share=am/total,
        distance_km=p$D[stations[1],stations[2]])
    list(profiles=profiles[stations,],tab=tab)
}
train <- period("2026-06-01")
test <- period("2026-06-08")
summary_table <- rbind(train$tab,test$tab)
write.csv(summary_table,file.path(output,"divvy-eda.csv"),row.names=FALSE)

# All drawing positions are in inches at the final printed size.
draw <- function(file){
    pdf(file,width=6.15,height=2.78,paper="special",family="Helvetica",useDingbats=FALSE,
        title="Divvy station graph and weekday departure profiles")
    on.exit(dev.off())
    grid.newpage()
    u <- function(x)unit(x,"in")
    ink <- "#152E40"
    muted <- "#475E6E"
    key <- c("#00689F","#B64906")
    label <- function(text,x,y,pt=8,col=ink,face=1,just="centre",rot=0)
        grid.text(text,u(x),u(y),just=just,rot=rot,
           gp=gpar(col=col,fontsize=pt,fontface=face,lineheight=1.02))
    link <- function(x,y,xx,yy,col=ink,lwd=1)
        grid.segments(u(x),u(y),u(xx),u(yy),gp=gpar(col=col,lwd=lwd,lineend="round"))
    mark <- function(x,y,j,size=2.9){
        if (j==1L) grid.circle(u(x),u(y),r=unit(size/2,"pt"),gp=gpar(fill=key[j],col=NA))
        else grid.polygon(u(as.vector(rbind(x,x-size/130,x+size/130))),
                          u(as.vector(rbind(y+size/115,y-size/165,y-size/165))),
                          id=rep(seq_along(x),each=3L),gp=gpar(fill=key[j],col=NA))
    }
    label("(a)  Station graph",.935,2.64,9.25,face=2)
    label("(b)  Weekday departures, June 1 to 5",4.035,2.64,9.25,face=2)
    link(1.89,.11,1.89,2.71,"#D5DEE4",.75)
    px <- .42+.106*xy[,1]
    py <- .17+.106*xy[,2]
    e <- which(upper.tri(p$C)&p$C==1L,arr.ind=TRUE)
    link(px[e[,1]],py[e[,1]],px[e[,2]],py[e[,2]],"#98ACB8",.52)
    grid.circle(u(px),u(py),r=unit(1.15,"pt"),gp=gpar(fill="#344F60",col=NA))
    i <- stations[1]
    j <- stations[2]
    link(.705,.925,px[i],py[i],key[1],.95)
    link(1.212,1.425,px[j],py[j],key[2],.95)
    grid.circle(u(px[stations]),u(py[stations]),r=unit(2.48,"pt"),gp=gpar(fill="white",col=NA))
    mark(px[i],py[i],1,4)
    mark(px[j],py[j],2,4.1)
    label("Indiana Ave",.675,.905,7.6,key[1],just="right")
    label("Shedd\nAquarium",1.24,1.47,7.6,key[2],just="left")
    label("N",1.48,2.33,7.6,muted,2)
    grid.segments(u(1.48),u(2.01),u(1.48),u(2.23),
      gp=gpar(lwd=1,col=muted,fill=muted),
      arrow=arrow(length=unit(.055,"in"),type="closed",angle=21))
    link(.11,.175,.64,.175,muted,1.15)
    link(c(.11,.64),.135,c(.11,.64),.215,muted,1.15)
    label("5 km",.375,.305,7.6,muted)
    fx <- function(x)2.45+3.56*x/24
    fy <- function(x).425+1.775*x/11
    grid.rect(u(fx(7)),u(fy(0)),width=u(fx(10)-fx(7)),height=u(fy(11)-fy(0)),
        just=c("left","bottom"),gp=gpar(fill="#E9EEF1",col=NA))
    ticks <- seq(0,10,2)
    link(fx(0),fy(ticks),fx(24),fy(ticks),"#CFD9DF",.63)
    link(fx(0),fy(0),fx(24),fy(0),"#879CA8",.78)
    label(ticks,2.365,fy(ticks),7.7,muted,just="right")
    times <- seq(0,24,3)
    label(times,fx(times),.282,7.7,muted)
    label("Hour of day in Chicago",fx(12),.085,8.3)
    label("Mean departures per hour",2.02,fy(5.5),8.3,rot=90)
    for (k in 1:2){
        x <- fx(.5+0:23)
        y <- fy(train$profiles[k,])
        grid.lines(u(x),u(y),gp=gpar(col=key[k],lwd=1.25,linejoin="round"))
        mark(x,y,k,if(k==1)3.1 else 3.5)
        lx <- c(2.44,4.63)[k]
        link(lx,2.36,lx+.23,2.36,key[k],1.3)
        mark(lx+.115,2.36,k,if(k==1)3.6 else 4.2)
        label(p$sites$name[stations[k]],lx+.29,2.36,8.05,just="left")
    }
}
draw(file.path(output,"divvy-eda.pdf"))
print(summary_table,row.names=FALSE)
