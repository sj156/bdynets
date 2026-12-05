group <- "competitors"
script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
source(file.path(dirname(normalizePath(script)), "workstation-common.R"))
