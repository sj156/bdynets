#!/usr/bin/env Rscript
# Manuscript Sections 5.1 and 5.2, benchmarks arm.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
script <- normalizePath(script, mustWork = TRUE)
source(file.path(dirname(script), "..", "experiments", "directed-grid", "study2-cli.R"))
study2_cli("benchmarks", script, commandArgs(TRUE))
