# Produce this list once from the frozen bundle. The launchers only read it.
root <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])))
target <- file.path(root,"data","manifest.csv")
ids <- c("smoke","reference","large")
r <- do.call(rbind,lapply(ids,function(key) {
  file <- paste0(key,".rds")
  path <- file.path(root,"data",file)
  d <- readRDS(path)
  data.frame(key,app=d$app,name=d$name,file,sites=ncol(d$Y),train=length(d$tr),
       online=min(d$te)-max(d$tr)-1L,origins=length(d$te),valid=sum(d$mask),lags="1/2",
       terms=nrow(d$pairs),sha256=digest::digest(file=path,algo="sha256"))
}))
if(file.exists(target)) {
  old <- read.csv(target,stringsAsFactors=FALSE)
  stopifnot(isTRUE(all.equal(old,r,check.attributes=FALSE)))
} else write.csv(r,target,row.names=FALSE)
print(r)
