args <- commandArgs(TRUE)
stopifnot(length(args)==4L,args[3] %in% c("smoke","full"))
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
script <- gsub("~+~"," ",script,fixed=TRUE)
root <- normalizePath(args[1],mustWork=TRUE)
parent <- normalizePath(args[2],mustWork=TRUE)
setwd(dirname(normalizePath(script)))
source("../../results.R")
workers <- min(2L,as.integer(args[4]))
smoke <- identical(args[3],"smoke")
dir <- file.path(parent,"competitors")
if(smoke) dir <- file.path(dir,"checks")
sa_dir <- file.path(dir,"sa_pgss")
dir.create(sa_dir,recursive=TRUE,showWarnings=FALSE)
lock <- filelock::lock(file.path(dir,"run.lock"),timeout=Inf)
stopifnot(!is.null(lock))
data <- file.path(root,"data")
engine <- normalizePath("../../../../bdynets/R/rolling-neural-models.R")
source(engine)
source("../../neural.R")
files <- c("run.R","../../neural.R",engine,file.path(data,c("counts_monthly.csv","adjacency_binary.csv")),
           system.file("R","bdynets.rdb",package="bdynets",mustWork=TRUE))
hash <- setNames(unname(tools::md5sum(files)),basename(files))
stopifnot(!anyNA(hash))
manifest <- file.path(dir,"sources.rds")
if(file.exists(manifest)) stopifnot(identical(readRDS(manifest),hash)) else saveRDS(hash,manifest)
panel <- read.csv(file.path(data,"counts_monthly.csv"),check.names=FALSE)
A <- as.matrix(read.csv(file.path(data,"adjacency_binary.csv"),row.names=1,check.names=FALSE))
raw <- as.matrix(panel[,-(1:2)])
stopifnot(identical(dim(raw),c(72L,552L)),identical(colnames(raw),rownames(A)),
          identical(rownames(A),colnames(A)),all(A==t(A)),all(raw>=0),
          all(as.Date(panel$date)==seq(as.Date("2010-01-01"),by="month",length.out=72)))
Y <- raw[13:72,]
i <- 1:72
Q <- cbind((i-30)/18,sin(2*pi*i/12),cos(2*pi*i/12))
seeds <- if(smoke) 202612121L else 202612121:202612125
saveRDS(list(seeds=seeds,blocks=colnames(Y),dates=panel$date[13:72]),file.path(dir,"design.rds"))
obs <- Y[49:60,]
score <- function(model,mu,seed=NA_integer_,nlpd=NA_real_,coverage=NA_real_) {
  stopifnot(identical(dim(mu),dim(obs)),all(is.finite(mu)),all(mu>=0))
  data.frame(model,seed,year=2015,cells=length(obs),total=sum(mu),actual=sum(obs),RMSE=sqrt(mean((mu-obs)^2)),
             MAE=mean(abs(mu-obs)),NLPD=nlpd,coverage)
}
if(smoke) {
  z <- bdynets::gls_sa_pgss(Y[,1:2],1:36,37:48,49:60,seed=202612120L)
  stopifnot(identical(dim(z$mean),c(12L,2L)),all(is.finite(z$logprob)))
  message("sa-PGSS smoke check passed")
} else {
  message(Sys.time()," sa-PGSS, 552 blocks")
  chunks <- split(1:552,ceiling((1:552)/12))
  paths <- parallel::mclapply(chunks,function(ix) {
    dest <- file.path(sa_dir,paste0("blocks-",ix[1],".rds"))
    if(!file.exists(dest)) {
      # Preserve the package's per-series seed when fitting consecutive chunks.
      fit <- bdynets::gls_sa_pgss(Y[,ix],1:36,37:48,49:60,
                     seed=as.integer(202612120+104729*(ix[1]-1)))
      saveRDS(fit,paste0(dest,".tmp"))
      stopifnot(file.rename(paste0(dest,".tmp"),dest))
      message(Sys.time()," sa-PGSS through block ",max(ix))
    }
    dest
  },mc.cores=if(.Platform$OS.type=="windows") 1L else workers,mc.preschedule=FALSE)
  stopifnot(all(vapply(paths,is.character,logical(1))))
  fits <- lapply(paths,readRDS)
  combine <- function(n) do.call(cbind,unname(lapply(fits,"[[",n)))
  sa <- setNames(lapply(c("mean","logprob","lower","upper","validation_scores"),combine),
                 c("mean","logprob","lower","upper","validation_scores"))
  stopifnot(all(is.finite(sa$logprob)),identical(colnames(sa$mean),colnames(Y)))
  saveRDS(sa,file.path(sa_dir,"forecasts.rds"))
  write.csv(data.frame(block=colnames(Y),do.call(rbind,lapply(fits,"[[","selected"))),
            file.path(sa_dir,"selected.csv"),row.names=FALSE)
  s <- score("sa-PGSS",sa$mean,nlpd=-mean(sa$logprob),coverage=mean(obs>=sa$lower & obs<=sa$upper))
  write.csv(s,file.path(sa_dir,"scores.csv"),row.names=FALSE)
}
network_panel <- list(Y=raw,covariates=Q,graph=list(A=A),
                      split=list(train=13:48,validation=49:60,test=61:72))
scores <- list()
for (method in c("stgcn","graph-wavenet")) for (seed in seeds) {
  label <- if(method=="stgcn") "STGCN" else "Graph WaveNet"
  dest <- file.path(dir,sub(" ","_",label),seed)
  path <- file.path(dest,"forecasts.rds")
  if(!file.exists(path)) {
    mu <- train_network(network_panel,method,seed,dest,args[3],workers,chicago=TRUE)
    bdynets::bdynets_atomic_write(path,function(tmp) saveRDS(mu,tmp))
  }
  mu <- readRDS(path)
  stopifnot(identical(colnames(mu),colnames(Y)))
  scores[[length(scores)+1L]] <- score(label,mu,seed)
}
byseed <- do.call(rbind,scores)
write.csv(byseed,file.path(dir,"seed-scores.csv"),row.names=FALSE)
summary <- aggregate(cbind(RMSE,MAE,total,actual)~model,byseed,mean)
summary$cells <- length(obs)
summary$year <- 2015
summary$NLPD <- summary$coverage <- NA_real_
if(!smoke) {
  pn <- read.csv(file.path(dir,"pnar","scores.csv"))
  pn <- pn[pn$year==2015,names(summary)]
  stopifnot(nrow(pn)==6L,all(pn$cells==length(obs)),all(pn$actual==sum(obs)))
  summary <- rbind(pn,s[,names(summary)],summary)
}
summary$coverage95 <- summary$coverage
if(smoke) write.csv(summary,file.path(dir,"scores.csv"),row.names=FALSE) else publish_scores(parent,summary)
print(summary)
message(Sys.time()," Finished Chicago competitors")
