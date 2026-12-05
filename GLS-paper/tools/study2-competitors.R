#!/usr/bin/env Rscript
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script <- normalizePath(gsub("~+~", " ", script, fixed = TRUE), mustWork = TRUE)
source(file.path(dirname(script), "..", "experiments", "study2", "bootstrap.R"))
source(file.path(dirname(script), "..", "experiments", "results-layout.R"))
study_entry(2L, commandArgs(TRUE), function(opts) s2_main("competitors", script, opts))
