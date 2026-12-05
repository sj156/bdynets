args <- commandArgs(TRUE)
out <- args[2]
archive <- file.path(args[1],"divvy-summer-common-inputs.zip")
obs <- read.csv(unz(archive,"evaluation.csv"))
ids <- read.csv(unz(archive,"edges.csv"))$Edge
times <- unique(obs$timestamp)
stopifnot(length(times)==168,identical(obs$edge,rep(ids,168)),identical(obs$timestamp,rep(times,each=24)))
Y <- matrix(obs$observed,ncol=24,byrow=TRUE)
group <- args[3]
spec <- readRDS(file.path(out,paste0(group,"-configuration.rds")))
read <- function(path) read.csv(path,check.names=FALSE)
rows <- list()
for (arm in "reference") {
  folder <- file.path(out,"competitors")
  score <- function(model,path,seed=0L) {
    df <- read(path)
    stopifnot(identical(names(df),c("timestamp",ids)),identical(df$timestamp,times))
    p <- as.matrix(df[ids])
    stopifnot(all(is.finite(p)),all(p>=0))
    do.call(rbind,lapply(0:3,function(block) {
      i <- if (block==0) 1:168 else (1:56)+56*(block-1)
      e <- p[i,]-Y[i,]
      data.frame(arm,model,seed,block,cells=length(e),mae=mean(abs(e)),mse=mean(e^2),bias=mean(e))
    }))
  }
  if (group=="glss") {
  base <- file.path(out,"gls-block-1",paste0(arm,"-glss-1.csv"))
  rows <- c(rows,list(score("GLSS",base)))
  if (spec$matched) {
    parts <- lapply(2:3,function(b) read(file.path(out,paste0("gls-block-",b),sprintf("%s-glss-%d.csv",arm,b))))
    path <- file.path(out,"gls-block-1","matched-refits.csv")
    write.csv(do.call(rbind,c(list(read(base)[1:56,]),parts)),path,row.names=FALSE)
    rows <- c(rows,list(score("GLSS matched refits",path)))
  }
  } else {
    for (m in c("PNAR1","PNAR2","Ridge-PNAR2","Threshold-NAR","sa-PGSS"))
      rows <- c(rows,list(score(m,file.path(folder,paste0(m,".csv")))))

  for (m in c("Graph-WaveNet",if (arm=="reference") "STGCN"))
    for (s in spec$seeds) rows <- c(rows,list(score(m,file.path(folder,sprintf("%s-%d.csv",m,s)),s)))
  }
}
reports <- file.path(out,"reports")
dir.create(reports,showWarnings=FALSE)
raw <- do.call(rbind,rows)
write.csv(raw,file.path(reports,paste0(group,"-seed-scores.csv")),row.names=FALSE)
summary <- aggregate(cbind(mae,mse,bias)~arm+model+block+cells,raw,mean)
summary$rmse <- sqrt(summary$mse)
summary$mse <- NULL
write.csv(summary,file.path(reports,paste0(group,"-august-comparison.csv")),row.names=FALSE)
print(subset(summary,block==0),row.names=FALSE)
