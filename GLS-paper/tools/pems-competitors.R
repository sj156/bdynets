#!/usr/bin/env Rscript
# PeMS, competitors. Actions: plan (default), data, run, report.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
script <- normalizePath(script, mustWork = TRUE)
source(file.path(dirname(script), "..", "applications", "pems", "cli.R"))
pems_arm_cli("competitors", script, commandArgs(TRUE))
