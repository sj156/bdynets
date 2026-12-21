args <- commandArgs(TRUE)
source(file.path(args[1],"../../../../bdynets/R/forecast-metrics.R"))
out <- args[2]
source(file.path(args[1],"../../results.R"))
archive <- file.path(args[1],"divvy-summer-common-inputs.zip")
obs <- read.csv(unz(archive,"evaluation.csv"))
ids <- read.csv(unz(archive,"edges.csv"))$Edge
times <- unique(obs$timestamp)
stopifnot(length(times)==168,identical(obs$edge,rep(ids,168)),identical(obs$timestamp,rep(times,each=24)))
Y <- matrix(obs$observed,ncol=24,byrow=TRUE)
group <- args[3]
family <- if (group=="adaptive") "glss" else group
spec <- readRDS(file.path(out,paste0(family,"-configuration.rds")))
read <- function(path) read.csv(path,check.names=FALSE)
rows <- list()
for (arm in "reference") {
  score <- function(model,path,seed=0L) {
    df <- read(path)
    stopifnot(identical(names(df),c("timestamp",ids)),identical(df$timestamp,times))
    p <- as.matrix(df[ids])
    stopifnot(all(is.finite(p)),all(p>=0))
    if (model %in% c("GLSS","Adaptive GLS/GLSS","sa-PGSS")) {
      distribution <- if (model=="Adaptive GLS/GLSS") "GLSS" else model
      dist <- readRDS(file.path(dirname(path),paste0(distribution,"-distribution.rds")))
      stopifnot(identical(dist$timestamp,times),identical(dist$ids,ids))
    } else dist <- poisson_count_forecast(Y,p)
    do.call(rbind,lapply(0:3,function(block) {
      i <- if (block==0) 1:168 else (1:56)+56*(block-1)
      m <- forecast_metrics(Y[i,],p[i,],dist$lower[i,],dist$upper[i,],dist$logprob[i,])
      data.frame(arm,model,seed,block,cells=length(i)*24L,count_MAE=m[[1]],count_RMSE=m[[2]],
                 coverage95=m[[3]],width95=m[[4]],mean_neg_log_prob=m[[5]])
    }))
  }
  if (group=="adaptive") {
    rows <- list(score("Adaptive GLS/GLSS",file.path(divvy_fit_path(out,"adaptive_gls"),"august-forecasts.csv")))
  } else if (group=="glss") {
    rows <- list(score("GLSS",file.path(divvy_fit_path(out,"gls"),"august-forecasts.csv")))
  } else {
    for (m in c("PNAR1","PNAR2","Ridge-PNAR2","Threshold-NAR","sa-PGSS"))
      rows <- c(rows,list(score(m,file.path(divvy_competitor_path(out,m),paste0(m,".csv")))))

  for (m in c("Graph-WaveNet",if (arm=="reference") "STGCN"))
    for (s in spec$seeds) rows <- c(rows,list(score(m,file.path(divvy_competitor_path(out,m),sprintf("%s-%d.csv",m,s)),s)))
  }
}
reports <- file.path(out,"reports")
dir.create(reports,showWarnings=FALSE)
raw <- do.call(rbind,rows)
write.csv(raw,file.path(reports,paste0(group,"-seed-scores.csv")),row.names=FALSE)
metrics <- c("count_MAE","count_RMSE","coverage95","width95","mean_neg_log_prob")
summary <- aggregate(raw[metrics],raw[c("arm","model","block","cells")],mean)
publish <- function(table, name) {
  tmp <- tempfile(tmpdir=reports)
  on.exit(unlink(tmp))
  write.csv(table,tmp,row.names=FALSE)
  stopifnot(file.rename(tmp,file.path(reports,name)))
}
publish(summary,paste0(group,"-august-comparison.csv"))
if (group=="competitors") {
  totals <- subset(summary,block==0)
  publish_scores(out, data.frame(model=totals$model,cells=totals$cells,
    RMSE=totals$count_RMSE,MAE=totals$count_MAE,NLPD=totals$mean_neg_log_prob,
    coverage95=totals$coverage95))
}
other <- if (group=="glss") "competitors" else "glss"
peer <- file.path(reports,paste0(other,"-august-comparison.csv"))
if (group!="adaptive" && file.exists(peer) && identical(spec,readRDS(file.path(out,paste0(other,"-configuration.rds"))))) {
  both <- rbind(summary,read(peer))
  stopifnot(nrow(both)==32L,length(unique(both$model))==8L)
  publish(both[order(both$block,both$model),],"august-comparison.csv")
}
groups <- c("glss","competitors","adaptive")
tables <- file.path(reports,paste0(groups,"-august-comparison.csv"))
if (all(file.exists(tables)) && file.exists(file.path(divvy_fit_path(out,"adaptive_gls"),"complete.rds"))) {
  stopifnot(identical(readRDS(file.path(out,"glss-configuration.rds")),
                      readRDS(file.path(out,"competitors-configuration.rds"))))
  combined <- do.call(rbind,lapply(tables,read))
  stopifnot(nrow(combined)==36L, length(unique(combined$model))==9L,
            !anyDuplicated(combined[c("model","block")]), all(combined$cells[combined$block==0]==4032L))
  publish(combined[order(combined$block,combined$model),],"august-comparison-with-adaptive.csv")
}
print(subset(summary,block==0),row.names=FALSE)
