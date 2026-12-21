#!/usr/bin/env Rscript
# Summarize the primary one-step fit using only saved forecasts.
args <- commandArgs(TRUE)
if (length(args) != 1L || !startsWith(args, "--results-dir="))
  stop("Usage: Rscript GLS-paper/tools/divvy-paired-errors.R --results-dir=/path/to/results")
out <- file.path(sub("^--results-dir=", "", args), "divvy-summer")
entry <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
root <- file.path(dirname(normalizePath(gsub("~+~", " ", entry, fixed=TRUE))),
                  "../applications/divvy/workstation")
archive <- file.path(root, "divvy-summer-common-inputs.zip")
obs <- read.csv(unz(archive, "evaluation.csv"))
edges <- read.csv(unz(archive, "edges.csv"))
ids <- edges$Edge
times <- unique(obs$timestamp)
stopifnot(length(ids)==24L, length(times)==168L, !anyDuplicated(ids),
          identical(obs$timestamp,rep(times,each=24)), identical(obs$edge,rep(ids,168)))
y <- matrix(obs$observed,ncol=24,byrow=TRUE)
errs <- function(path) {
  pred <- read.csv(path,check.names=FALSE)
  stopifnot(identical(names(pred),c("timestamp",ids)),identical(pred$timestamp,times))
  p <- as.matrix(pred[ids])
  stopifnot(all(is.finite(p)), all(p>=0))
  abs(p-y)
}
source(file.path(root,"../../results.R"))
glss <- errs(file.path(divvy_fit_path(out,"gls"),"august-forecasts.csv"))
spec <- readRDS(file.path(out,"competitors-configuration.rds"))
seeds <- spec$seeds
wave <- lapply(seeds,function(s) errs(file.path(divvy_competitor_path(out,"Graph-WaveNet"),sprintf("Graph-WaveNet-%d.csv",s))))
cells <- data.frame(day=substr(obs$timestamp,1,10),route=obs$edge,
                    glss=as.vector(t(glss)),wavenet=as.vector(t(Reduce("+",wave)/length(seeds))))
cells$gain <- cells$wavenet-cells$glss
summarize <- function(key) aggregate(cells[c("glss","wavenet","gain")],cells[key],mean)
day <- summarize("day")
route <- summarize("route")
route <- cbind(route, edges[match(route$route,ids),c("origin_display_name","destination_display_name")])
cross <- summarize(c("day","route"))
stopifnot(nrow(day)==21L,nrow(route)==24L,nrow(cross)==504L)
overall <- mean(cells$gain)
stopifnot(all.equal(overall,mean(day$gain)),all.equal(overall,mean(route$gain)))
reports <- file.path(out,"reports")
for (group in c("glss","competitors")) {
  scores <- read.csv(file.path(reports,paste0(group,"-august-comparison.csv")))
  model <- if (group=="glss") "GLSS" else "Graph-WaveNet"
  saved <- scores$count_MAE[scores$block==0 & scores$model==model]
  calculated <- if (group=="glss") mean(cells$glss) else mean(cells$wavenet)
  stopifnot(length(saved)==1L,abs(saved-calculated)<1e-8)
}
for (item in c("day","route","cross"))
  write.csv(get(item),file.path(reports,paste0("paired-mae-",item,".csv")),row.names=FALSE)
pdf(file.path(reports,"paired-mae.pdf"),width=10,height=7)
par(mar=c(5,5,3,1))
plot(as.Date(day$day),day$gain,type="h",lwd=3,col=ifelse(day$gain>0,"#18766d","#a84c37"),
     xlab="August workday",ylab="WaveNet MAE minus GLSS MAE (trips)",main="Paired errors by workday")
abline(h=0); abline(h=overall,lty=2)
ord <- order(route$gain)
barplot(route$gain[ord],names.arg=route$route[ord],las=2,
        col=ifelse(route$gain[ord]>0,"#18766d","#a84c37"),
        ylab="WaveNet MAE minus GLSS MAE (trips)",main="Paired errors by OD route")
abline(h=0); abline(h=overall,lty=2)
dev.off()
cat(sprintf("%s profile, %d WaveNet seed(s), 4,032 paired cells. Positive gain favors GLSS.\n",spec$mode,length(seeds)))
cat(sprintf("August MAE: GLSS %.6f, WaveNet %.6f; GLSS gain %+.6f trips.\n",mean(cells$glss),mean(cells$wavenet),overall))
for (key in c("day","route")) {
  x <- get(key)
  gain <- x$gain
  loo <- (sum(gain)-gain)/(length(gain)-1)
  cat(sprintf("%s: GLSS wins %d/%d; ties %d; median gain %+.3f; leave-one-out August gain [%+.3f, %+.3f].\n",
              key,sum(gain>0),length(gain),sum(gain==0),median(gain),min(loo),max(loo)))
  print(x[c(which.max(gain),which.min(gain)),],row.names=FALSE)
}
cat("Output:",reports,"\n")
