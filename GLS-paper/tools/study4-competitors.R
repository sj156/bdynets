#!/usr/bin/env Rscript
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script <- normalizePath(gsub("~+~", " ", script, fixed = TRUE), mustWork = TRUE)
source(file.path(dirname(script), "..", "experiments", "04-sign-reversal", "driver.R"))
source(file.path(dirname(script), "..", "experiments", "results-layout.R"))
study_entry(4L, commandArgs(TRUE), function(opts) s4_main("competitors", script, opts))
