library(bdynets)
args=commandArgs(TRUE)
out=normalizePath(args[1])
source("../../results.R")
source("../competitors.R")
panel=readRDS(file.path(out,"data.rds"))
step=function(script,...){
 status=system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(c(script,...))))
 if(status!=0)stop("Competitor process failed")
}
for(job in c("pnar","sa_pgss","stgcn","gwn")){
 dest=competitor_path(out,job)
 dir.create(dest,recursive=TRUE,showWarnings=FALSE)
 if(file.exists(file.path(dest,"predictions.csv")))next
 message(Sys.time()," Starting ",job)
 tryCatch(pems_competitor(job,panel,out,normalizePath("../workstation/scripts"),2L,list(profile="pilot"),step),
  error=function(e)message(job," failed: ",conditionMessage(e)))
}
