args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
if (length(script) == 1L) setwd(dirname(normalizePath(script)))

rmarkdown::render("network-research-report-electricity.Rmd", envir = new.env(),
  params = list(export = "--export" %in% commandArgs(trailingOnly = TRUE)))
