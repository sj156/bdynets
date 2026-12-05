# Rscript --vanilla summarize_four_metrics.R SCORE_ROOT FIRST LAST
args <- commandArgs(TRUE)
stopifnot(length(args)==3L)
root <- normalizePath(args[1],mustWork=TRUE)
ids <- seq.int(as.integer(args[2]),as.integer(args[3]))
stopifnot(length(ids)>0, min(ids)>=1, max(ids)<=100)
strengths <- c(.15,.20,.25,.30)
methods <- c(GLS="Full GLS", GLSS="GLSS", "poisson-lasso"="Poisson lasso",
             "graph-wavenet"="Graph WaveNet", "pnar-1"="PNAR(1)",
             "pnar-2"="PNAR(2)", "sa-pgss"="sa-PGSS")
metrics <- c(MAE="Count MAE", RMSE="Count RMSE", Coverage90="90% coverage (%)",
             Width90="90% interval width")
scores <- do.call(rbind,lapply(ids,function(id) do.call(rbind,lapply(strengths,function(rho) {
  path <- file.path(root,sprintf("rep-%03d",id),sprintf("rho-%03d",round(rho*100)),"scores.rds")
  if (dir.exists(file.path(root,sprintf("rho-%03d",round(rho*100)))))
    path <- file.path(root,sprintf("rho-%03d",round(rho*100)),sprintf("rep-%03d",id),"scores.rds")
  x <- readRDS(path)
  z <- x$scores
  stopifnot(identical(x$identity$level,.90),nrow(z)==7L,
            all(z$replicate==id),all(z$rho==rho),all(z$test_cells==2250L),
            setequal(z$method,names(methods)),!anyDuplicated(z$method),
            all(is.finite(z$MAE)),all(is.finite(z$RMSE)),all(z$RMSE>=z$MAE-1e-10))
  absent <- z$method=="graph-wavenet"
  stopifnot(all(is.na(z$Coverage90)==absent),all(is.na(z$Width90)==absent),
            all(z$Coverage90[!absent]>=0 & z$Coverage90[!absent]<=100),
            all(z$Width90[!absent]>=0))
  z
}))))
stopifnot(nrow(scores)==length(ids)*28L,
          !anyDuplicated(scores[c("replicate","rho","method")]),
          length(unique(scores$panel_sha256))==length(ids)*4L)
values <- function(metric,method,rho) {
  x <- scores[[metric]][scores$method==method & scores$rho==rho]
  x[is.finite(x)]
}
groups <- expand.grid(metric=names(metrics),method=names(methods),rho=strengths,
                      stringsAsFactors=FALSE)
distribution <- do.call(rbind,lapply(seq_len(nrow(groups)),function(i) {
  g <- groups[i,]
  x <- values(g$metric,g$method,g$rho)
  stats <- if(length(x)) c(mean(x),sd(x),sd(x)/sqrt(length(x)),quantile(x,c(.25,.5,.75),names=FALSE))
           else rep(NA_real_,6)
  data.frame(g,n=length(x),mean=stats[1],sd=stats[2],MCSE=stats[3],
             Q1=stats[4],median=stats[5],Q3=stats[6])
}))
out <- file.path(root,sprintf("summary/rep-%03d-%03d",min(ids),max(ids)))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
write.csv(scores,file.path(out,"panel-scores.csv"),row.names=FALSE,na="")
write.csv(distribution,file.path(out,"distribution.csv"),row.names=FALSE,na="")

draw_figure <- function(path) {
  width <- 431
  height <- 252
  plot_metrics <- metrics[c("MAE","RMSE")]
  cairo_pdf(path,width=width/72,height=height/72,family="sans",pointsize=10)
  on.exit(dev.off())
  palette <- c(GLS="#427EAB",GLSS="#CF6746","poisson-lasso"="#359982",
    "graph-wavenet"="#B578A6","pnar-1"="#7DBDD6","pnar-2"="#DBA13A","sa-pgss"="#90939C")
  fill <- unname(palette[names(methods)])
  edge <- adjustcolor(fill,red.f=.65,green.f=.65,blue.f=.65)
  ink <- "#25313A"
  left <- 35+104*(seq_along(strengths)-1)
  right <- left+78
  bottom <- c(139,29)
  top <- bottom+88
  par(mar=rep(0,4),oma=rep(0,4),xaxs="i",yaxs="i",family="sans",
      lend="butt",fg=ink,col.axis=ink)
  for(i in seq_along(plot_metrics)) for(j in seq_along(strengths)) {
    metric <- names(plot_metrics)[i]
    v <- lapply(names(methods),function(m) values(metric,m,strengths[j]))
    present <- which(lengths(v)>0)
    limits <- extendrange(unlist(v),f=.055)
    if(diff(limits)==0) limits <- limits+c(-1,1)*max(.01,abs(limits[1])*.05)
    ticks <- pretty(limits,n=4)
    ticks <- ticks[ticks>=limits[1] & ticks<=limits[2]]
    par(fig=c(left[j]/width,right[j]/width,bottom[i]/height,top[i]/height),
        new=(i!=1L || j!=1L))
    plot.new()
    plot.window(xlim=c(.35,length(methods)+.65),ylim=limits)
    abline(h=ticks,col="#E1E5E7",lwd=.45)
    axis(2,at=ticks,labels=format(ticks,trim=TRUE,scientific=FALSE),las=1,
         mgp=c(0,.28,0),tcl=-.16,cex.axis=.75,lwd=0,lwd.ticks=.55,col.ticks="#829098")
    if(length(ids)==1L) {
      points(present,unlist(v[present]),pch=21,bg=fill[present],col=edge[present],cex=.8)
    } else {
      boxes <- boxplot(v[present],plot=FALSE)
      bxp(boxes,at=present,add=TRUE,axes=FALSE,frame.plot=FALSE,show.names=FALSE,
          boxwex=.65,boxfill=fill[present],border=edge[present],
          boxlwd=.7,medlwd=.7,whisklwd=.7,staplelwd=.7,whisklty=1,
          outpch=16,outcex=.3,outcol=edge[present])
    }
    if(i==1L) mtext(bquote(rho==.(sprintf("%.2f",strengths[j]))),
                       side=3,line=.45,cex=.95,font=2)
  }
  par(fig=c(0,1,0,1),new=TRUE,mar=rep(0,4))
  plot.new()
  plot.window(c(0,width),c(0,height))
  text(rep(5.5,length(plot_metrics)),(bottom+top)/2,unname(plot_metrics),
       srt=90,cex=.84,font=2)
  legend_order <- c(1,5,2,6,3,7,4)
  legend(width/2,14.5,legend=unname(methods)[legend_order],
         fill=fill[legend_order],border=edge[legend_order],ncol=4,xjust=.5,yjust=.5,
         bty="n",cex=.76,x.intersp=.4,y.intersp=.85)
}
draw_figure(file.path(out,"forecast-errors.pdf"))

sample_note <- if(length(ids)>1L)
  sprintf("%d independent panels per signal strength. Entries are means with between-panel standard deviations in parentheses.",length(ids)) else
  "one panel per signal strength."
table <- c("\\begin{table}[!htbp]","\\centering",
  paste0("\\caption{Rolling one-step forecast scores over ",sample_note," Each panel contains 2,250 test counts, including zeros. RMSE is computed within each panel before averaging. Coverage is expressed as a percentage and includes both interval endpoints. Bold identifies the lowest unrounded mean MAE or RMSE. Dashes indicate unavailable predictive intervals for Graph WaveNet.}"),
  "\\label{tab:sign_reversal_forecast}","\\small","\\setlength{\\tabcolsep}{5pt}",
  "\\begin{tabular}{@{}lrrrr@{}}","\\toprule",
  "Method & $\\rho=0.15$ & $\\rho=0.20$ & $\\rho=0.25$ & $\\rho=0.30$ \\\\")
for(metric in names(metrics)) {
  table <- c(table,"\\midrule",
    paste0("\\multicolumn{5}{@{}l}{\\textit{",gsub("%","\\%",metrics[[metric]],fixed=TRUE),"}} \\\\"))
  best <- vapply(strengths,function(rho) {
    z <- distribution[distribution$metric==metric & distribution$rho==rho,]
    min(z$mean,na.rm=TRUE)
  },numeric(1))
  for(method in names(methods)) {
    cells <- vapply(seq_along(strengths),function(j) {
      z <- distribution[distribution$metric==metric & distribution$rho==strengths[j] &
                        distribution$method==method,]
      if(z$n==0L) return("--")
      digits <- if(metric=="Coverage90") 1L else 3L
      mean_text <- formatC(z$mean,format="f",digits=digits)
      if(metric %in% c("MAE","RMSE") && z$mean==best[j])
        mean_text <- paste0("\\textbf{",mean_text,"}")
      if(is.finite(z$sd)) paste0(mean_text," (",formatC(z$sd,format="f",digits=digits),")") else mean_text
    },character(1))
    table <- c(table,paste0(paste(c(methods[[method]],cells),collapse=" & ")," \\\\"))
  }
}
table <- c(table,"\\bottomrule","\\end{tabular}","\\end{table}")
writeLines(table,file.path(out,"forecast-table.tex"))
cat(nrow(scores),"panel scores verified. Four-metric summary in",out,"\n")

