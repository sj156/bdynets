#!/usr/bin/env Rscript
# Repository-level terminal entry point for the Orange County workday case.
arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)[1]
path <- normalizePath(gsub("~+~", " ", sub("^--file=", "", arg), fixed = TRUE))
runner <- file.path(dirname(dirname(path)), "applications", "pems", "workstation", "run.R")
status <- system2(file.path(R.home("bin"), "Rscript"),
                  shQuote(c("--vanilla", runner, commandArgs(TRUE))))
quit(status = status)
