#!/usr/bin/env Rscript
# Forward callers of the original CLI and function to the signal-strength subsection.
legacy_grid_main <- function(script) {
  paper_experiments <- dirname(dirname(normalizePath(script)))
  launcher <- file.path(paper_experiments, "directed-grid", "signal-strength", "run.R")
  implementation <- new.env(parent = environment())
  sys.source(launcher, envir = implementation)
  implementation$legacy_grid_main(launcher)
}

if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  legacy_grid_main(gsub("~+~", " ", script, fixed = TRUE))
}
