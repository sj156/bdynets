#!/usr/bin/env Rscript
# Rscript resume-study2.R [plan|run]
args <- commandArgs(TRUE)
if (length(args) > 1L) stop("Use plan or run")
action <- match.arg(if (length(args)) args else "plan", c("plan", "run"))
root <- normalizePath(Sys.getenv("STUDY2_ROOT", "/Volumes/SANDISK SSD/GLS-study2"), mustWork = TRUE)
paper <- normalizePath(Sys.getenv("GLS_PAPER", "~/Documents/GitHub/bdynets/GLS-paper"), mustWork = TRUE)
gls <- file.path(root, "study2-gls")
base <- file.path(gls, "mean_neg_log_prob", "rolling-half")
folder <- function(i) file.path(base, sprintf("rep-%03d", i), "paired")
if (!all(dir.exists(c(base, file.path(root, "study2-data", "rolling-half"))))) stop("Study roots missing")
status <- function(i) {
  f <- file.path(folder(i), "worker.rds")
  if (file.exists(f)) readRDS(f)$status else "missing"
}
states <- vapply(1:10, status, "")
print(data.frame(replicate = 1:10, paired_GLS = states), row.names = FALSE)
pending <- which(states != "complete")
if (!length(pending)) quit()
here <- file.path(paper, "experiments", "study2")
source(file.path(here, "io.R"))
reference <- file.path(folder(1), "fits", "physical_static", "static_physical")
expected <- readRDS(file.path(reference, "job.rds"))$identity$runtime
actual <- s2_runtime(here)
mismatch <- names(expected)[!vapply(names(expected), function(k) identical(expected[[k]], actual[[k]]), logical(1))]
if (length(mismatch)) {
  message("Runtime differs in ", paste(mismatch, collapse = ", "),
          ". Use the original R environment (R_LIBS can select its library).")
  if (action == "run") stop("Runtime preflight failed")
}
# Saved draw manifests reference the original absolute output path.
stored <- readRDS(file.path(reference, "draw_store.rds"))$path
original <- sub("/mean_neg_log_prob/rolling-half/.*$", "", stored)
stopifnot(basename(original) == "study2-gls")
if (action == "run" && !identical(normalizePath(original, mustWork = FALSE), gls)) {
  if (file.exists(original) || nzchar(Sys.readlink(original), keepNA = FALSE))
    stop("Existing original output path points elsewhere: ", original)
  dir.create(dirname(original), recursive = TRUE, showWarnings = FALSE)
  if (!file.symlink(gls, original)) stop("Cannot link original draw path: ", original)
}
entry <- file.path(paper, "tools", "study2-gls.R")
for (i in pending) {
  if (action == "run") {
    # Budget a whole paired replicate plus temporary files, including retries.
    space <- system2("df", c("-Pk", shQuote(gls)), stdout = TRUE)
    free_kib <- as.numeric(strsplit(trimws(tail(space, 1)), "[[:space:]]+")[[1]][4])
    if (!is.finite(free_kib) || free_kib < 26 * 1024^2)
      stop("Less than 26 GiB available before replicate ", i, ". Free space and rerun.")
  }
  opts <- c("--vanilla", entry, paste0("--action=", action), "--profile=full",
            "--study=paired", paste0("--replicate=", i), "--workers=1", "--cores=4",
            "--dss-loss=mean_neg_log_prob", paste0("--output=", if (action == "run") original else gls),
            paste0("--data-root=", file.path(root, "study2-data")))
  rc <- system2(file.path(R.home("bin"), "Rscript"), vapply(opts, shQuote, ""))
  if (rc != 0L || (action == "run" && status(i) != "complete"))
    stop("Replicate ", i, " did not finish. Inspect ", file.path(folder(i), "worker.log"))
}
