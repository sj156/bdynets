# Local application driver; run from this directory.
options(warn=1)
args <- commandArgs(TRUE)
arg <- function(key,def){
 x <- grep(paste0("^--",key,"="),args,value=TRUE)
 if(length(x)>1)stop("Repeated argument")
 if(length(x))sub("^[^=]*=","",x) else def
}
stopifnot(all(grepl("^--(cores|action|output|method|chunk|profile)=",args)))
what <- match.arg(arg("action","plan"),c("plan","run","report"))
target <- match.arg(arg("method","both"),c("both","graphMoDE","MoDE"))
profile <- match.arg(arg("profile","pilot"),c("pilot","test"))
method <- if(target=="both")c("graphMoDE","MoDE") else target
cores <- as.integer(arg("cores","8"))
folder <- arg("output",if(profile=="pilot")"results" else "tests")
chunk <- as.integer(arg("chunk","250"))
stopifnot(cores>=1,chunk>=1)
if(what=="report"){
 stopifnot(folder=="results",profile=="pilot",target=="both")
 rmarkdown::render("Divvy.Rmd",quiet=TRUE)
 quit(save="no")
}
source("fit.R")
total <- if(profile=="pilot")4000L else 12L
burn <- total%/%2L
jobs <- expand.grid(id=1:4,method=method,stringsAsFactors=FALSE)
hashes <- function(files) vapply(files,function(x) digest::digest(file=x,algo="sha256"),"")
files <- c("pilot.cpp","include/trigamma.h","fit.R","gate.R","run.R","compile.R","input/panel.rds")
meta <- list(hash=hashes(files),R=R.version.string,Rcpp=as.character(packageVersion("Rcpp")),
             sweeps=total,warmup=burn,ids=rownames(train),m0=m0)
print(meta[c("hash","sweeps","warmup","m0")]);print(jobs)
if(what=="plan")quit(save="no")
dir.create(folder,showWarnings=FALSE,recursive=TRUE)
source("compile.R")
save_atomic <- function(x,path){
 tmp <- tempfile(tmpdir=dirname(path))
 saveRDS(x,tmp,compress=FALSE)
 stopifnot(identical(x,readRDS(tmp)),file.rename(tmp,path))
}
run <- function(j){
 graph <- jobs$method[j]=="graphMoDE"; id <- jobs$id[j]
 tag <- paste0(jobs$method[j],"-",id)
 out <- file.path(folder,paste0(tag,".rds"))
 cp <- file.path(folder,paste0(tag,".checkpoint"))
 ident <- c(meta,list(chain=id,method=jobs$method[j],start=261209900+id,sweep=261211900+id))
 if(file.exists(out)){
   val <- readRDS(out);stopifnot(identical(ident,val$meta),val$i==total)
   return(tag)
 }
 if(file.exists(cp)){
   job <- readRDS(cp);stopifnot(identical(job$meta,ident))
   assign(".Random.seed",job$rng,envir=.GlobalEnv)
 }else{
   state <- init(id,graph)
   job <- list(meta=ident,state=state,initial_z=state$z,i=0L,seconds=0,
               z=matrix(0L,total,nrow(train)),d=matrix(0,total,10L),stats=NULL,
               snap=list())
 }
 while(job$i<total){
   t <- proc.time()[3]
   for(i in (job$i+1L):min(total,job$i+chunk)){
     s <- step(job$state)
     if(is.null(job$stats))job$stats <- matrix(NA_real_,total,length(s$stats),
                                         dimnames=list(NULL,names(s$stats)))
     job$stats[i,] <- s$stats
     job$z[i,] <- s$z
     job$d[i,] <- s$d
     # Full diagnostics use every draw. Forecasts take a balanced systematic subset.
     if(i>burn && (profile=="test" || i%%10L==0L))job$snap[[as.character(i)]] <- s$a
     job$i <- i; job$state <- s
   }
   job$seconds <- unname(job$seconds+proc.time()[3]-t)
   job$rng <- .Random.seed
   cat(tag,job$i,round(job$seconds,1),"s",round(s$stats["logLik"],1),"logLik\n")
   if(job$i<total)save_atomic(job,cp)
 }
 stopifnot(all(is.finite(job$stats)),all(job$z %in% 1:10),all(job$d>.8 & job$d<.999),
           all(is.finite(unlist(job$snap))),identical(meta$hash,hashes(files)))
 save_atomic(job,out)
 if(file.exists(cp)&&identical(readRDS(cp)$meta,ident))stopifnot(file.remove(cp))
 tag
}
ans <- parallel::mclapply(seq_len(nrow(jobs)),run,mc.cores=min(cores,nrow(jobs)),
                          mc.set.seed=FALSE,mc.preschedule=FALSE)
stopifnot(identical(unlist(ans,use.names=FALSE),paste0(jobs$method,"-",jobs$id)))
capture.output(sessionInfo(),file=file.path(folder,"session.txt"))
