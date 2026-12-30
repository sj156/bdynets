#!/usr/bin/env Rscript
root <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])))
source(file.path(root,"launch.R"))
study_entry("linux", root, commandArgs(TRUE))
