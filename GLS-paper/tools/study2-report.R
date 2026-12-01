#!/usr/bin/env Rscript
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script <- normalizePath(gsub("~+~", " ", script, fixed = TRUE), mustWork = TRUE)
source(file.path(dirname(script), "..", "experiments", "study2", "bootstrap.R"))
s2_main("report", script, commandArgs(TRUE))
