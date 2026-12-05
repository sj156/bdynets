#!/usr/bin/env Rscript
# Divvy application. Actions: plan (default), data, run, report.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script <- normalizePath(gsub("~+~", " ", script, fixed = TRUE), mustWork = TRUE)
root <- file.path(dirname(script), "..", "applications", "divvy", "workstation")
source(file.path(root, "workstation-common.R"))
divvy_main("competitors", root, commandArgs(TRUE))
