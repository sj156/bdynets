#!/usr/bin/env Rscript
# No fitting, simulation, or overwriting of scientific results.
args <- commandArgs(TRUE)
if(length(args)>2L) stop("Usage: dry-check.R [PAPER [HANDOFF_INPUTS]]")
file <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
here <- dirname(normalizePath(gsub("~+~"," ",file,fixed=TRUE),mustWork=TRUE))
root <- dirname(here)
run <- function(file,options) {
  log <- suppressWarnings(system2(file.path(R.home("bin"),"Rscript"),
          shQuote(c("--vanilla",file,options)),stdout=TRUE,stderr=TRUE))
  if(!is.null(attr(log,"status"))) stop(paste(c(file,log),collapse="\n"),call.=FALSE)
  log
}
for(s in list.files(here,pattern="[.]R$",full.names=TRUE)) invisible(parse(s))
paths <- c("study1","study2","study3","study4","chicago","divvy","pems")
checks <- list(study1="T50-error25",study2="10 replicates",study3="local-on-transmit-on",
               study4="rho-030",chicago="552 blocks",divvy="divvy-summer-24h",pems="3455 valid test cells")
scratch <- tempfile("plan-")
dir.create(scratch)
for (study in paths) for (arm in c("gls","competitors")) {
  script <- file.path(root,"tools",paste0(study,"-",arm,".R"))
  plan <- run(script,c("--action=plan","--cores=10",paste0("--results-dir=",scratch),
                       if(study=="pems") "--profile=pilot"))
  if(!any(grepl(checks[[study]],plan,fixed=TRUE)))
    stop("Review ",study," ",arm," design: ",paste(plan,collapse="\n"))
  message(study," ",arm," plan OK")
}
if(length(args)==2L) {
  handoff <- normalizePath(args[2],mustWork=TRUE)
  plan <- run(file.path(root,"tools","remote-gls.R"),
              c("--action=plan","--cores=56",paste0("--bundle=",handoff)))
  for(pattern in c("/270 complete","Method jobs: 400","Method fits: 200"))
    if(!any(grepl(pattern,plan,fixed=TRUE))) stop("Review handoff: ",paste(plan,collapse="\n"))
  message("Handoff input hashes and study plans OK")
}
cat(run(file.path(here,"check.R"),head(args,1L)),sep="\n")
