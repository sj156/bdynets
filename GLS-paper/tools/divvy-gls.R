#!/usr/bin/env Rscript
# Divvy application. Actions: plan (default), data, run, report.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script <- normalizePath(gsub("~+~", " ", script, fixed = TRUE), mustWork = TRUE)
root <- file.path(dirname(script), "..", "applications", "divvy", "workstation")
source(file.path(root, "workstation-common.R"))
args <- commandArgs(TRUE)
if (!any(startsWith(args,"--results-dir="))) args <- c(args,"--results-dir=/Volumes/MCMC/GLS")
if (!any(startsWith(args,"--cores="))) args <- c(args,"--cores=10")
# The published full comparison already has three vanilla fits. Identify a copy
# using its original configurations. The .done files are scheduling markers.
option <- function(key, default) {
  prefix <- paste0("--",key,"=")
  selected <- args[startsWith(args,prefix)]
  if (length(selected)>1L) stop("Repeated --",key)
  if (length(selected)) substring(selected,nchar(prefix)+1L) else default
}
parent <- path.expand(option("results-dir","/Volumes/MCMC/GLS"))
action <- match.arg(option("action","plan"),c("plan","data","run","report"))
horizon <- match.arg(option("horizon","both"),c("both","one-step","24h"))
reference <- read.csv(file.path(root,"..","published-vanilla.csv"),stringsAsFactors=FALSE)
config <- reference[basename(reference$path)=="glss-configuration.rds",]
archived <- any(unname(tools::md5sum(file.path(parent,config$path)))==config$md5,na.rm=TRUE)
if (archived && action %in% c("plan","run")) {
  # The original plan checks CLI options, hash-compatible scientific sources
  # and profiles without touching the result directory or creating markers.
  plan <- c(args[!startsWith(args,"--action=")],"--action=plan")
  invisible(capture.output(divvy_main("glss", root, plan)))
  selected <- reference[horizon=="both" | reference$horizon==horizon,]
  sums <- unname(tools::md5sum(file.path(parent,selected$path)))
  bad <- is.na(sums) | sums!=selected$md5
  if (any(bad)) stop("Published vanilla result is missing or changed: ",paste(selected$path[bad],collapse=", "))
  # Pass the same normalized selections accepted by the original validation.
  mode <- match.arg(option("profile","full"),c("full","smoke"))
  args <- c(args[!grepl("^--(action|profile|horizon)=",args)],paste0("--action=",action),
            paste0("--profile=",mode),paste0("--horizon=",horizon))
  message("Verified published Divvy vanilla outputs. Only adaptive fits are scheduled.")
} else divvy_main("glss", root, args)
source(file.path(root,"adaptive","launch.R"))
divvy_adaptive(root,args,published_archive=archived)
