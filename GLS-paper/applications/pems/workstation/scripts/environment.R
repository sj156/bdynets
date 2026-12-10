entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
project <- dirname(dirname(normalizePath(gsub("~+~", " ", entry, fixed = TRUE))))
setwd(project)
.libPaths(c(file.path(project, "library"), .libPaths()))
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
if (!requireNamespace("bdynets", quietly = TRUE) ||
    !"lag480_counts" %in% names(formals(bdynets::gls_fit_general))) {
  stop("Install the bundled two-lag package with run.R --action=setup.")
}
