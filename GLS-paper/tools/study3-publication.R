#!/usr/bin/env Rscript
# Work in the original hierarchical Linux bundle. No data generation or installs.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
paper <- dirname(dirname(normalizePath(script, mustWork = TRUE)))
# Match run-linux.sh when invoked directly from the unpacked Linux installation.
library_path <- file.path(dirname(paper), "R-library")
if (dir.exists(library_path)) .libPaths(c(library_path, .libPaths()))
for (f in c("archive.R","analysis.R","diagnostics.R","finish.R"))
  source(file.path(paper, "experiments", "03-surges", "publication", f))

main <- function(args) {
  keys <- sub("^--([^=]+)=.*$", "\\1", args)
  opt <- list(action="plan", `results-dir`="inputs", cores="56", reserve="40")
  # Keep the original shell launcher and --bundle spelling usable.
  keys[keys == "bundle"] <- "results-dir"
  if (any(!grepl("^--[a-z-]+=.+$",args)) || anyDuplicated(keys) || !all(keys %in% names(opt)))
    stop("Use --action=data|plan|run|report --results-dir=inputs [--cores=56] [--reserve=40].")
  opt[keys] <- as.list(sub("^--[^=]+=", "", args))
  if (opt$action == "check") opt$action <- "plan"
  if (!opt$action %in% c("data","plan","run","report") || !grepl("^[0-9]+$",opt$cores) ||
      !grepl("^[0-9]+$",opt$reserve)) stop("Invalid action, core budget or disk reserve in GiB.")
  cores <- as.integer(opt$cores)
  reserve <- as.integer(opt$reserve)
  if (is.na(cores) || cores < 1L || is.na(reserve) || reserve < 1L)
    stop("Choose a positive core budget and disk reserve.")
  if (opt$action == "run" && cores < 4L) stop("Allow four cores per fit for the original Linux run.")
  Sys.unsetenv(c("BDYNETS_FLAT_STUDY_ROOT","BDYNETS_STUDY3_QUEUE","BDYNETS_STUDY3_PILOT_SCHEDULE"))
  Sys.setenv(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
             VECLIB_MAXIMUM_THREADS="1", BLIS_NUM_THREADS="1", GOTO_NUM_THREADS="1",
             R_LIBS=paste(.libPaths(), collapse=.Platform$path.sep))
  bundle <- normalizePath(opt[["results-dir"]], mustWork = TRUE)
  path <- file.path(bundle, "remote.lock")
  if (opt$action %in% c("run","report")) {
    lock <- filelock::lock(path,timeout=0)
    if (is.null(lock)) stop("The original launcher still owns remote.lock. Inspect active or paused jobs first.")
    on.exit(filelock::unlock(lock))
  } else if (s3_locked(path)) {
    message("Another launcher holds remote.lock. This is a live inventory only.")
  }
  a <- s3_open(paper, bundle)
  if (opt$action == "data") {
    message("Verified all 200 frozen Study 3 panels. No fits started.")
    return(invisible(NULL))
  }
  scan <- s3_scan(a)
  s3_inventory(a, scan)
  if (any(scan$jobs$status == "invalid")) stop("Inspect invalid records in inventory.csv before resuming.")
  if (opt$action == "plan") {
    free <- s3_free(a)
    slots <- min(cores, unname(parallelly::availableCores(logical=FALSE))) %/% 4L
    message(sprintf("Free %.1f GiB. Reserve %d GiB. Capacity for %.0f concurrent fits.",
                    free, reserve, max(0, min(slots, floor((free - reserve)/2)))))
    if (!a$compatible) message("Runtime mismatch. Restore the original R and package library before fitting.")
    if (is.null(a$config)) message("No existing adaptive configuration. A run here would start a fresh cohort.")
    return(invisible(NULL))
  }
  if (opt$action == "run") scan <- s3_finish(a, scan, cores, reserve)
  s3_report(a, scan)
}

main(commandArgs(TRUE))
