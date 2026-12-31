#!/usr/bin/env Rscript
# Run the real CLI in its own process. Sourcing job.R in a test process can
# otherwise hide missing bindings in the command-line diagnostic workers.
root <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])))
args <- commandArgs(TRUE)
if(length(args)>2L)stop("Usage: verify-launcher.R [run-divvy|run-pems|chicago-nb] [smoke output directory]")
host <- if(length(args))args[1L] else "run-divvy"
out <- if(length(args)>1L)path.expand(args[2L]) else tempfile("launcher-check-")
source(file.path(root,"launch.R"))
source(file.path(root,"competitors.R"))
source(file.path(root,"stream.R"))
stopifnot(host%in%study_hosts)
plan <- study_plan(root,host,"smoke")
check <- function() {
  cmd <- c("--vanilla",file.path(root,paste0(host,".R")),"--action=run","--profile=smoke",
           "--cores=4",paste0("--output=",out))
  status <- system2(file.path(R.home("bin"),"Rscript"),shQuote(cmd))
  if(status!=0L)stop("Smoke launcher exited with status ",status)
  vapply(seq_len(nrow(plan)),function(i){
    a <- plan[i,]
    folder <- file.path(out,"smoke",a$job)
    z <- read_result(a,folder)
    summaries <- list.files(file.path(folder,"diagnostics"),"^summary-[0-9]+[.]rds$")
    stopifnot(length(summaries)==1L+ceiling(a$terms/128),
              identical(z$row$status,"warning"),z$row$n==a$valid,
              is.finite(z$row$RMSE),is.finite(z$row$median_MAE),
              all(is.finite(z$result$distribution$metrics)),
              length(z$result$prediction$chunks)==2L)
    sha(file.path(folder,"receipt.rds"))
  },"")
}
first <- check()
stopifnot(identical(first,check()))
cat(host,"passed publication, scoring and restart checks for",nrow(plan),"jobs.\n")
