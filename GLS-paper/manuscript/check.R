#!/usr/bin/env Rscript
# Smoke checks for reporting only. No sampler calls.
args <- commandArgs(TRUE)
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
here <- dirname(normalizePath(gsub("~+~"," ",script,fixed=TRUE),mustWork=TRUE))
source(file.path(here,"replicates.R"))
rejected <- function(expr) inherits(try(expr,silent=TRUE),"try-error")
r <- read.csv(file.path(here,"inputs","study2-saved.csv"))
stopifnot(rejected(grid_means(r[-1,],r,"vanilla")),
          rejected(grid_means(r[c(1,1,3:nrow(r)),],r,"vanilla")))
x <- expand.grid(scenario=c("local-off-transmit-off","local-off-transmit-on","local-on-transmit-off"),
                 replicate=1:50,method=c("gls","gls-own","gls-dss","gls-own-dss","gls-tolerance","gls-own-tolerance"),
                 metric=c("mae","intensity_rmse","deviance","log_score","coverage95","width95"),
                 stringsAsFactors=FALSE)
x <- transform(x,case="03-surges",window="all",cells=6000,panel_md5=paste(scenario,replicate),
               value=ifelse(metric=="coverage95",.95,replicate+as.integer(method=="gls")))
ok <- surge_means(x)
stopifnot(all(ok$pairs[,2]=="+1.000"),all(ok$pooled[,5]=="95.00"),
          rejected(surge_means(x[-1,])),rejected(surge_means(rbind(x,x[1,]))))
x$panel_md5[1] <- "other"
stopifnot(rejected(surge_means(x)))
# Exercise both distributed readers with temporary fixtures. These values
# must never be passed to the manuscript renderer.
adaptive <- r
adaptive$model <- "adaptive"
adaptive$method <- paste0("adaptive_",adaptive$method)
both <- rbind(r,adaptive)
stopifnot(all(grid_means(both,r,"adaptive")==grid_means(both,r,"vanilla")))
bad <- both
bad$method[nrow(bad)] <- "adaptive_gls"
stopifnot(rejected(grid_means(bad,r,"adaptive")))
bad <- both
bad$seed[nrow(bad)] <- 1
stopifnot(rejected(grid_means(bad,r,"adaptive")))
panels <- read.csv(file.path(here,"inputs","surge-panels.csv"))
sha <- function(v) digest::digest(v,algo="sha256")
runtime <- list(baseline_pooling="adaptive",fixture=TRUE)
dir <- tempfile("reader-test-")
dir.create(dir)
saveRDS(list(runtime=runtime),file.path(dir,"config.rds"))
# x contains an intentionally broken hash from the previous test.
for(i in which(panels$scenario!="local-on-transmit-on")) {
  panel <- panels[i,]
  part <- x[x$scenario==panel$scenario & x$replicate==panel$replicate,]
  for(m in c("gls-own","gls")) {
    seed <- panel$seed+311L*match(m,c("gls-own","gls"))
    id <- list(method=m,profile="full",runtime=sha(runtime),seed=seed,controls=list(),
               chain_schedule=list(n_chains=4L,n_iter=15000L,burn_mcmc=5000L,thin=1L))
    scores <- part[part$method %in% paste0(m,c("","-dss","-tolerance")),setdiff(names(part),"panel_md5")]
    job <- list(identity=id,execution_controls=list(),case="03-surges",profile="full",method=m,
                status="complete",scenario=panel$scenario,replicate=panel$replicate,
                panel_md5=panel$panel_md5,method_seed=seed,fit_id=sha(id),scores=scores)
    job$record_id <- sha(job)
    f <- file.path(dir,panel$scenario,sprintf("rep-%05d",panel$replicate),m,"job.rds")
    dir.create(dirname(f),recursive=TRUE)
    saveRDS(job,f)
  }
}
stopifnot(identical(surge_means(read_jobs(dir,panels)),ok))
job$scores$value[1] <- 999
saveRDS(job,f)
stopifnot(rejected(read_jobs(dir,panels)))
job$record_id <- NULL
job$panel_md5 <- "mismatched-panel"
job$record_id <- sha(job)
saveRDS(job,f)
stopifnot(rejected(read_jobs(dir,panels)))

out <- tempfile("manuscript-")
stopifnot(system2(file.path(R.home("bin"),"Rscript"),
          shQuote(c("--vanilla",file.path(here,"build.R"),out)))==0L)
if(length(args)) {
  paper <- normalizePath(args[1],mustWork=TRUE)
  files <- list.files(out,"\\.tex$")
  src <- unlist(lapply(list.files(paper,"\\.tex$",full.names=TRUE),readLines,warn=FALSE))
  pattern <- "\\\\resultrows\\{[^}]+\\}"
  includes <- unlist(regmatches(src,gregexpr(pattern,src)))
  expected <- paste0(sub("\\}$","",sub("^.*\\{","",includes)),".tex")
  stopifnot(length(files)>0,setequal(files,expected))
  for(f in files) if(!identical(readLines(file.path(out,f)),readLines(file.path(paper,"results",f))))
      stop("Table differs: ",f)
  message(length(files)," TeX fragments agree with the manuscript.")
}
message("Reporting checks passed.")
