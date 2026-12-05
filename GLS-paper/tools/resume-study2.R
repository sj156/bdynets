#!/usr/bin/env Rscript
# Rscript resume-study2.R [plan|run] [--results-dir=/absolute/parent]
args <- commandArgs(TRUE)
parent_arg <- args[startsWith(args, "--results-dir=")]
args <- args[!startsWith(args, "--results-dir=")]
if (length(args) > 1L || length(parent_arg) > 1L) stop("Use [plan|run] [--results-dir=PATH]")
action <- match.arg(if (length(args)) args else "plan", c("plan", "run"))
root <- normalizePath(if (length(parent_arg)) sub("^--results-dir=", "", parent_arg) else
  Sys.getenv("STUDY2_ROOT", "/Volumes/SANDISK SSD/GLS-study2"), mustWork = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
checkout <- dirname(dirname(normalizePath(gsub("~+~", " ", script, fixed=TRUE))))
if (!file.exists(file.path(checkout,"experiments","study2","io.R"))) checkout <- "~/Documents/GitHub/bdynets/GLS-paper"
paper <- normalizePath(Sys.getenv("GLS_PAPER", checkout), mustWork=TRUE)
public <- file.path(root, "study2-directed-grid")
legacy <- dir.exists(file.path(root,"study2-gls","mean_neg_log_prob","rolling-half"))
flat <- if (legacy) length(parent_arg) > 0L && dir.exists(public) else
  length(parent_arg) > 0L || dir.exists(public)
if (flat) Sys.setenv(BDYNETS_FLAT_STUDY_ROOT=public)
gls <- if (flat) file.path(public, "workers", "gls") else file.path(root, "study2-gls")
base <- file.path(gls, "mean_neg_log_prob", "rolling-half")
folder <- function(i) if(flat) file.path(gls,sprintf("paired-rep-%03d",i)) else file.path(base,sprintf("rep-%03d",i),"paired")
if (!flat && !all(dir.exists(c(base, file.path(root, "study2-data", "rolling-half"))))) stop("Study roots missing")
status <- function(i) {
  f <- file.path(folder(i), "worker.rds")
  if (!file.exists(f)) return("missing")
  worker <- readRDS(f)
  profile <- worker$data$identity$profile
  if (!is.null(profile) && !identical(profile,"full")) stop("The full paired resume command found a ",profile," worker: ",f)
  worker$status
}
states <- vapply(1:10, status, "")
print(data.frame(replicate = 1:10, paired_GLS = states), row.names = FALSE)
pending <- which(states != "complete")
if (!length(pending)) quit()
here <- file.path(paper, "experiments", "study2")
source(file.path(here, "io.R"))
records <- if (flat) Sys.glob(file.path(public,"paired-*","rep-*","*","job.rds")) else
  Sys.glob(file.path(base,"rep-*","paired","fits","*","*","job.rds"))
if (flat) records <- records[basename(dirname(records)) %in% c("static-physical","dynamic-physical","dynamic-constant")]
if (length(records)) {
  expected <- readRDS(records[1L])$identity$runtime
  actual <- s2_runtime(here)
  mismatch <- names(expected)[!vapply(names(expected), function(k) identical(expected[[k]], actual[[k]]), logical(1))]
  if (length(mismatch)) {
    message("Runtime differs in ", paste(mismatch, collapse = ", "),
            ". Use the original R environment (R_LIBS can select its library).")
    if (action == "run") stop("Runtime preflight failed")
  }
}
original <- gls
stores <- file.path(dirname(records),"draw_store.rds")
stores <- stores[file.exists(stores)]
if (!flat && length(stores)) {
  # Saved draw manifests reference the original absolute output path.
  stored <- readRDS(stores[1L])$path
  original <- sub("/mean_neg_log_prob/rolling-half/.*$", "", stored)
  stopifnot(basename(original) == "study2-gls")
  if (action == "run" && !identical(normalizePath(original, mustWork = FALSE), gls)) {
    if (file.exists(original) || nzchar(Sys.readlink(original), keepNA = FALSE))
      stop("Existing original output path points elsewhere: ", original)
    dir.create(dirname(original), recursive = TRUE, showWarnings = FALSE)
    if (!file.symlink(gls, original)) stop("Cannot link original draw path: ", original)
  }
}
entry <- file.path(paper, "tools", "study2-gls.R")
for (i in pending) {
  if (action == "run") {
    # Budget a whole paired replicate plus temporary files, including retries.
    space <- system2("df", c("-Pk", shQuote(if (flat) root else gls)), stdout = TRUE)
    free_kib <- as.numeric(strsplit(trimws(tail(space, 1)), "[[:space:]]+")[[1]][4])
    if (!is.finite(free_kib) || free_kib < 26 * 1024^2)
      stop("Less than 26 GiB available before replicate ", i, ". Free space and rerun.")
  }
  opts <- c("--vanilla", entry, paste0("--action=", action), "--profile=full",
            "--study=paired", paste0("--replicate=", i), "--workers=1", "--cores=4",
            "--dss-loss=mean_neg_log_prob",
            if (flat) paste0("--results-dir=", root) else
              c(paste0("--output=", if (action == "run") original else gls),
                paste0("--data-root=", file.path(root, "study2-data"))))
  rc <- system2(file.path(R.home("bin"), "Rscript"), vapply(opts, shQuote, ""))
  if (rc != 0L || (action == "run" && status(i) != "complete"))
    stop("Replicate ", i, " did not finish. Inspect ", file.path(folder(i), "worker.log"))
}
