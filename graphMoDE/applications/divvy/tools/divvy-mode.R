#!/usr/bin/env Rscript
# Proposed model: Exp-W graphMoDE with the V5-E-A expert.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
script <- normalizePath(gsub("~+~", " ", script, fixed=TRUE), mustWork=TRUE)
source(file.path(dirname(script),"launch.R"))
divvy_launch("graphMoDE", dirname(dirname(script)), commandArgs(TRUE))
