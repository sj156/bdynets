# Rscript summarize_replicates.R ROOT FIRST LAST OUT
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L || any(!grepl("^[0-9]{1,3}$", args[2:3])))
  stop("Usage: Rscript summarize_replicates.R ROOT FIRST LAST OUT")
root <- normalizePath(args[1], mustWork = TRUE)
first <- as.integer(args[2])
last <- as.integer(args[3])
if (first < 1L || first > last || last > 100L) stop("Expected 1 <= FIRST <= LAST <= 100")
ids <- seq.int(first, last)
single_dir <- file.exists(file.path(root, "panels.csv"))
if (single_dir && length(ids) != 1L) stop("For a range, supply the parent of the rep-NNN directories")

strengths <- c(.15, .20, .25, .30)
methods <- c(GLS="Full GLS", GLSS="GLSS", "poisson-lasso"="Poisson lasso",
             "graph-wavenet"="Graph WaveNet", "pnar-1"="PNAR(1)",
             "pnar-2"="PNAR(2)", "sa-pgss"="sa-PGSS")
metrics <- c(deviance="Poisson deviance", MAE="Count MAE")
sha256 <- function(path) {
  if ("sha256sum" %in% getNamespaceExports("tools")) return(unname(tools::sha256sum(path)))
  digest::digest(file=path, algo="sha256")
}

read_replicate <- function(id) {
  dir <- if (single_dir) root else file.path(root, sprintf("rep-%03d",id))
  manifest <- read.csv(file.path(dir,"panels.csv"))
  scores <- read.csv(file.path(dir,"paper-evaluation","forecasts.csv"))
  times <- read.csv(file.path(dir,"paper-evaluation","by-time.csv"))
  require_condition <- function(ok, reason) {
    if (!isTRUE(ok)) stop(sprintf("rep-%03d: %s", id, reason), call.=FALSE)
  }
  keys <- c("replicate","rho","method","panel_sha256",names(metrics))
  require_condition(all(c("replicate","rho","case","master_seed","stream_number","panel_sha256") %in% names(manifest)) &&
    all(c(keys,"test_cells") %in% names(scores)) && all(c(keys,"time") %in% names(times)),
    "missing panel or scoring columns; regenerate with the study's data generator and score_paper_forecasts.R")
  manifest <- manifest[manifest$rho %in% strengths,,drop=FALSE]
  manifest <- manifest[order(manifest$rho),,drop=FALSE]
  require_condition(nrow(manifest)==4L && all(manifest$replicate==id) &&
    identical(manifest$rho,strengths) &&
    identical(manifest$case,sprintf("rho-%03d",round(100*strengths))) &&
    all(is.finite(manifest$master_seed)) && all(is.finite(manifest$stream_number)),
    "invalid four-panel manifest")
  compare <- function(x) all(x$replicate==id) && all(x$rho %in% strengths) &&
    all(x$method %in% names(methods)) &&
    all(vapply(x[names(metrics)],function(v) is.numeric(v) && all(is.finite(v) & v>=0),logical(1)))
  require_condition(compare(scores) && nrow(scores)==28L &&
    !anyDuplicated(scores[c("rho","method")]) && all(scores$test_cells==2250L),
    "expected seven finite scores per strength, each from 2,250 held-out counts")
  require_condition(compare(times) && nrow(times)==2100L &&
    all(times$time %in% 376:450) && !anyDuplicated(times[c("rho","method","time")]),
    "expected seven methods on the same 75 test times for every strength")
  hashes <- vapply(manifest$case, function(case) sha256(file.path(dir,case,"panel.rds")), character(1))
  require_condition(all(hashes==manifest$panel_sha256), "frozen panel checksum mismatch")
  for (data in list(scores, times)) {
    require_condition("panel_sha256" %in% names(data) &&
      all(data$panel_sha256==hashes[match(data$rho,strengths)]),
      "score file does not match the frozen panel; rerun score_paper_forecasts.R")
  }
  calculated <- aggregate(times[names(metrics)],times[c("rho","method")],mean)
  paired <- merge(scores,calculated,by=c("rho","method"),suffixes=c("",".check"))
  for (metric in names(metrics)) {
    require_condition(isTRUE(all.equal(paired[[metric]],paired[[paste0(metric,".check")]],
                                       tolerance=1e-9)), "panel and test-time scores disagree")
  }
  scores <- scores[order(scores$rho,match(scores$method,names(methods))),]
  list(scores=scores, manifests=manifest)
}
records <- lapply(ids, read_replicate)
panels <- do.call(rbind,lapply(records,"[[","manifests"))
if (anyDuplicated(panels$panel_sha256) || anyDuplicated(panels[c("master_seed","stream_number")]))
  stop("Replicates must have distinct frozen panels and generator RNG streams")
scores <- do.call(rbind,lapply(records,"[[","scores"))

# Each observation here is one panel's mean over the 75 x 30 test counts.
groups <- expand.grid(metric=names(metrics),method=names(methods),rho=strengths,
                      stringsAsFactors=FALSE)
group_values <- function(metric,method,rho) scores[[metric]][scores$rho==rho & scores$method==method]
distribution <- do.call(rbind,lapply(seq_len(nrow(groups)),function(i) {
  g <- groups[i,]
  x <- group_values(g$metric,g$method,g$rho)
  # Match the hinges and median drawn by R's boxplot(), including even sample sizes.
  qs <- grDevices::boxplot.stats(x)$stats[2:4]
  spread <- sd(x)
  data.frame(g,n=length(x),mean=mean(x),sd=spread,MCSE=spread/sqrt(length(x)),
             Q1=qs[1],median=qs[2],Q3=qs[3])
}))

out <- args[4]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if (!dir.exists(out)) stop("Could not create output directory: ",out)

write_plot <- function(path) {
  colors <- c("#265775","#AC4C20",rep("#48666F",length(methods)-2L))
  pdf(path,width=8.7,height=8.5,useDingbats=FALSE)
  on.exit(dev.off())
  layout(matrix(seq_len(length(strengths)*length(metrics)),ncol=2,byrow=TRUE),widths=c(1.22,1))
  par(oma=c(2.2,.4,1.5,.6), mgp=c(2,.5,0),tcl=-.24,cex=1,xaxs="i")
  y <- rev(seq_along(methods))
  for (i in seq_along(strengths)) for (col in seq_along(metrics)) {
    metric <- names(metrics)[col]
    par(mar=c(1.9,if (col==1) 6.7 else 1.1,if (i==1) 2.3 else 1.25,.55))
    values <- scores[[metric]][scores$rho==strengths[i]]
    limits <- extendrange(values,f=.06)
    if (limits[1]==limits[2]) limits <- limits + c(-1,1)*max(abs(limits[1])*.05,.01)
    plot(0,0,type="n",xlim=limits,ylim=c(.5,length(y)+.5),axes=FALSE,xlab="",ylab="")
    ticks <- axTicks(1)
    ticks <- ticks[ticks>=limits[1] & ticks<=limits[2]]
    abline(v=ticks,col="#E1E6E8",lwd=.6)
    axis(1,at=ticks,lwd=0,lwd.ticks=.55,cex.axis=.81)
    segments(limits[1],par("usr")[3],limits[2],par("usr")[3],lwd=.55,xpd=NA)
    if (col==1) {
      axis(2,at=y,labels=unname(methods),las=1,tick=FALSE,cex.axis=.88)
      mtext(sprintf("Strength (rho) = %.2f",strengths[i]),side=3,line=.22,adj=0,cex=.83)
    }
    if (i==1) mtext(metrics[[metric]],side=3,line=1.3,cex=1.04,font=2)
    for (j in seq_along(methods)) {
      value <- group_values(metric,names(methods)[j],strengths[i])
      if (length(value)==1L) {
        points(value,y[j],pch=19,col=colors[j],cex=.84)
      } else {
        boxplot(value,at=y[j],boxwex=.55,horizontal=TRUE,add=TRUE,axes=FALSE,ann=FALSE,
                border=colors[j],col=adjustcolor(colors[j],alpha.f=.38),
                outpch=20,outcex=.42,whisklty=1,medlwd=1.6)
      }
    }
  }
  title <- if (length(ids)==1L) sprintf("One independent panel per strength (replicate %d)",first) else
    sprintf("%d independent panels per strength (replicates %d to %d)",length(ids),first,last)
  mtext(title,outer=TRUE,side=3,line=.15,font=2,cex=.96)
  mtext("Mean over 2,250 held-out counts per panel. Horizontal scales vary by strength and metric.",
        outer=TRUE,side=1,line=.50,cex=.80)
}

# Validate every replicate before publishing any file. Render to temporary
# files in the destination so an incomplete PDF is never exposed.
temp_files <- vapply(c("scores","summary","plot"),function(tag) tempfile(tag,tmpdir=out),character(1))
publish <- function() {
  on.exit(unlink(temp_files))
  write.csv(scores,temp_files[1],row.names=FALSE,na="")
  write.csv(distribution,temp_files[2],row.names=FALSE,na="")
  write_plot(temp_files[3])
  dest <- file.path(out,c("panel-scores.csv","distribution.csv","forecast-boxplots.pdf"))
  for (i in seq_along(dest)) if (!file.rename(temp_files[i],dest[i]))
    stop("Could not publish ",dest[i])
}
publish()
message(nrow(scores)," scores across ",length(ids)," independent panels per strength. ",
        if (length(ids)==1L) "The plot uses one point per method, without a distribution estimate." else
        "Boxplots use one test-window mean per panel.")
