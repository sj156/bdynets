script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Use Rscript run.R from the example directory.")
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
base <- dirname(normalizePath(script, mustWork = TRUE))
report <- "washington-state-ferries-report.Rmd"
if (!rmarkdown::pandoc_available()) stop("Rendering requires Pandoc.")
rmarkdown::render(file.path(base, report), knit_root_dir = base, envir = new.env())
