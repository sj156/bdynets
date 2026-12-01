#!/usr/bin/env Rscript
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script <- normalizePath(gsub("~+~", " ", script, fixed = TRUE), mustWork = TRUE)
source(file.path(dirname(script), "..", "experiments", "study.R"))
study_arm_cli(3L, "gls", script, c("--action=report", commandArgs(TRUE)))
