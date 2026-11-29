#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
value <- function(prefix, default = NULL) {
  z <- grep(paste0("^", prefix, "="), args, value = TRUE)
  if (length(z)) sub(paste0("^", prefix, "="), "", z[1L]) else default
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE),
                                    value = TRUE)[1L])
here <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))
project_dir <- dirname(here)
result <- value("--result-dir", file.path(project_dir, "output",
  if ("--smoke" %in% args) "smoke_validation" else
    if ("--quick" %in% args) "quick" else "full"))

files <- c(
  BDCN_PNAR = file.path(result, "tables", "predictive_performance.csv"),
  saPGSS = file.path(result, "tables", "sa_pgss_benchmark_performance.csv"),
  Deep = file.path(result, "deep_benchmarks", "deep_predictive_performance.csv"))
missing <- files[!file.exists(files)]
if (length(missing)) stop("Missing benchmark results: ", paste(missing, collapse = ", "))

tabs <- lapply(files, read.csv, check.names = FALSE)
keep <- c("signal", "Model", "RMSEIntensity", "PoissonDeviance", "MAECount",
          "LogScore", "Coverage95", "Width95", "RuntimeSeconds")
tabs <- lapply(tabs, function(z) {
  for (nm in setdiff(keep, names(z))) z[[nm]] <- NA_real_
  z[, keep]
})
out <- do.call(rbind, tabs)
rownames(out) <- NULL
out <- out[order(out$signal, out$RMSEIntensity), ]
write.csv(out, file.path(result, "tables", "all_benchmark_performance.csv"),
          row.names = FALSE)
print(out, row.names = FALSE, digits = 4)
