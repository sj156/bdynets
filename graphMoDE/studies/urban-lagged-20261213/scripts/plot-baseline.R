# Rebuild all manuscript summaries from the published CSVs, without any draws.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
study <- normalizePath(args[1])
out <- args[2]
stopifnot(!file.exists(out),dir.create(out,recursive=TRUE))
source(file.path(study,"../../../bdynets/R/gmde-urban-parameter-traces.R"))
pos <- read.csv(file.path(study,"data/sites.csv"))
fits <- read.csv(file.path(study,"results/comparison.csv"))
data <- list()
z <- list()
for(m in c("graph","mode")) {
    r <- file.path(study,"results",m)
    a <- read.csv(file.path(r,"sites.csv"))
    stopifnot(identical(pos$site_id,a$site_id))
    if(m=="graph") z$truth <- a$group
    stopifnot(identical(z$truth,a$group))
    z[[m]] <- a$pooled_Dahl
    data[[m]] <- list(trace=read.csv(file.path(r,"traces.csv.gz")))
}
maps <- function(){
    par(mar=rep(0,4),family="Helvetica",xaxs="i",yaxs="i")
    plot.new()
    plot.window(xlim=c(0,33),ylim=c(0,13.55))
    pal <- c("#69A5C1","#E7C362","#95BA84","#C3A3C9","#E7997E")
    extra <- c("#C3CFD9","#B0C8BC","#CEBBA8","#B7B7D1","#CCD3AC")
    for (i in 1:3){
        left <- .35+(i-1)*11
        y <- z[[i]]
        cols <- pal
        if(i>1) {
            match <- as.integer(clue::solve_LSAP(table(factor(z$truth,1:5),factor(y,1:10)),maximum=TRUE))
            cols <- character(10);cols[match] <- pal;cols[-match] <- extra
        }
        x1 <- left+pos$col-1; y1 <- pos$row+.36
        rect(x1,y1,x1+1,y1+1,col=cols[y],border="white",lwd=.9)
        text(x1+.50,y1+.50,y,cex=.85,col="#142E3D")
        text(left+5,12.91,c("Generating groups","Exp-W","MoDE")[i],font=2,cex=1.18,col="#122D3D")
        sub <- if(i==1) "5 types, 20 cells each" else sprintf("%d groups    ARI %.4f",fits$occupied[i-1],fits$ARI[i-1])
        text(left+5,12.06,sub,cex=.9,col="#385568")
    }
    for(j in 1:5){
        x<-c(.58,7.42,12.82,19.89,25.17)[j]
        rect(x,.21,x+.60,.81,col=pal[j],border=NA)
        text(x+.84,.51,c("Residential","Office","Commuting","Steady","Retail / leisure")[j],adj=c(0,.5),cex=.86,col="#162F3E")
    }
}
pdf(file.path(out,"partitions.pdf"),width=11,height=4.52,useDingbats=FALSE)
maps()
invisible(dev.off())
ragg::agg_png(file.path(out,"partitions.png"),width=2200,height=904,res=200,background="white")
maps()
invisible(dev.off())
for(m in c("graph","mode")){
    graph <- m=="graph"
    pdf(file.path(out,paste0(m,"-parameters-overview.pdf")),width=11,height=if(graph)9.8 else 13.2,useDingbats=FALSE)
    vars <- if(graph)c("h","kappa",paste0("d",1:10)) else c(paste0("d",1:10),paste0("pi",1:10))
    labels <- if(graph)c("h","kappa",paste0("d[",1:10,"]")) else c(paste0("d[",1:10,"]"),paste0("pi[",1:10,"]"))
    .gmde_urban_trace_scalar_page(data,m,vars,labels,if(graph)"Exp-W  /  Graph parameters and discounts" else "MoDE  /  Discounts and mixture weights",if(graph)4 else 5,if(graph)3 else 4)
    invisible(dev.off())
}
