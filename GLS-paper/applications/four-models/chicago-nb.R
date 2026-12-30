#!/usr/bin/env Rscript
root <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])))
source(file.path(root,"launch.R"))
source(file.path(root,"competitors.R"))
source(file.path(root,"diagnostics.R"))
source(file.path(root,"metrics.R"))
source(file.path(root,"stream.R"))
study_entry("chicago-nb",root,commandArgs(TRUE))
