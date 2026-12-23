#!/usr/bin/env Rscript
# Matched graph-free competitor: MoDE with the same V5-E-A expert.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
script <- normalizePath(gsub("~+~", " ", script, fixed=TRUE), mustWork=TRUE)
source(file.path(dirname(script),"launch.R"))
divvy_launch("MoDE", dirname(dirname(script)), commandArgs(TRUE))
