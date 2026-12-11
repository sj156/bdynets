#!/usr/bin/env Rscript
# Chicago burglary competitors arm. Actions: plan (default), run, report.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
script <- normalizePath(script, mustWork = TRUE)
source(file.path(dirname(script), "..", "applications", "chicago-crime", "formal", "cli.R"))
chicago_arm_cli("competitors", script, commandArgs(TRUE))
