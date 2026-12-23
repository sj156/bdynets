#!/usr/bin/env Rscript
# Joint diagnostics, forecasts and reporting from completed chains only.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
script <- normalizePath(gsub("~+~", " ", script, fixed=TRUE), mustWork=TRUE)
source(file.path(dirname(script),"launch.R"))
divvy_launch("comparison", dirname(dirname(script)), commandArgs(TRUE))
