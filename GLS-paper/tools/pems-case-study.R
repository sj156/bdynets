#!/usr/bin/env Rscript
# Repository-level terminal entry point for the Orange County workday case.
arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)[1]
path <- normalizePath(gsub("~+~", " ", sub("^--file=", "", arg), fixed = TRUE))
# With a Study-style profile/arm or report, use the new PeMS launcher.
# Keep the original workstation commands available for archived GLSS runs.
args <- commandArgs(TRUE)
if (any(grepl("^--(arm|profile|model|seed)=",args)) || "--action=report" %in% args) {
  arm <- grep("^--arm=",args,value=TRUE)
  if (length(arm)>1L) stop("Repeated --arm.")
  arm <- if (length(arm)) sub("^--arm=","",arm) else "gls"
  if (!arm %in% c("gls","competitors")) stop("Choose --arm=gls or competitors.")
  source(file.path(dirname(dirname(path)),"applications","pems","cli.R"))
  pems_arm_cli(arm,path,args[!startsWith(args,"--arm=")])
  quit(status=0L)
}
runner <- file.path(dirname(dirname(path)), "applications", "pems", "workstation", "run.R")
status <- system2(file.path(R.home("bin"), "Rscript"),
                  shQuote(c("--vanilla", runner, commandArgs(TRUE))))
quit(status = status)
