#!/usr/bin/env Rscript
# Rscript resume-study2.R [plan|run] [--model=both|vanilla|adaptive] [--results-dir=/absolute/parent]
args <- commandArgs(TRUE)
parent_arg <- args[startsWith(args, "--results-dir=")]
model_arg <- args[startsWith(args, "--model=")]
args <- args[!startsWith(args, "--results-dir=") & !startsWith(args, "--model=")]
if (length(args) > 1L || length(parent_arg) > 1L || length(model_arg) > 1L)
  stop("Use [plan|run] [--model=both|vanilla|adaptive] [--results-dir=PATH]")
action <- match.arg(if (length(args)) args else "plan", c("plan", "run"))
model <- if (length(model_arg)) sub("^--model=", "", model_arg) else "both"
if (!model %in% c("vanilla", "adaptive", "both")) stop("--model must be both, vanilla or adaptive.")
adaptive <- model == "adaptive"
default_root <- if (dir.exists("/Volumes/MCMC/GLS/study2-data")) "/Volumes/MCMC/GLS" else "/Volumes/SANDISK SSD/GLS-study2"
root <- normalizePath(if (length(parent_arg)) sub("^--results-dir=", "", parent_arg) else
  Sys.getenv("STUDY2_ROOT", default_root), mustWork = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
checkout <- dirname(dirname(normalizePath(gsub("~+~", " ", script, fixed=TRUE))))
if (!file.exists(file.path(checkout,"experiments","study2","io.R"))) checkout <- "~/Documents/GitHub/bdynets/GLS-paper"
paper <- normalizePath(Sys.getenv("GLS_PAPER", checkout), mustWork=TRUE)
public <- file.path(root, "study2-directed-grid")
legacy <- dir.exists(file.path(root,"study2-gls","mean_neg_log_prob","rolling-half"))
flat <- if (legacy) length(parent_arg) > 0L && dir.exists(public) else
  length(parent_arg) > 0L || dir.exists(public)
if (adaptive) {
  # Use the archived input layout even if no vanilla fit has been copied.
  archived <- dir.exists(file.path(root, "study2-data", "rolling-half"))
  flat <- dir.exists(file.path(public, "workers", "generation")) || !archived
}
if (flat) Sys.setenv(BDYNETS_FLAT_STUDY_ROOT=public) else Sys.unsetenv("BDYNETS_FLAT_STUDY_ROOT")
gls <- if (flat) file.path(public, "workers", "gls") else file.path(root, "study2-gls")
base <- file.path(gls, "mean_neg_log_prob", "rolling-half")
here <- file.path(paper, "experiments", "study2")
entry <- file.path(paper, "tools", "study2-gls.R")
source(file.path(here, "io.R"))

if (model == "both") {
  # The canonical family launcher verifies and reuses committed vanilla fits,
  # including ones made by the older package, and schedules missing fits only.
  if (!dir.exists(file.path(root,"study2-data","rolling-half")) &&
      !dir.exists(file.path(public,"workers","generation"))) stop("Missing frozen paired Study 2 inputs: ",root)
  opts <- c("--vanilla",entry,paste0("--action=",action),"--study=paired","--model=both",
    "--cores=4","--workers=1",paste0("--results-dir=",root))
  run <- function(opts) {
    rc <- system2(file.path(R.home("bin"),"Rscript"),vapply(opts,shQuote,""))
    if (rc != 0L) quit(status=rc)
  }
  if (action == "plan") run(opts) else for (i in seq_len(10L)) {
    space <- system2("df", c("-Pk", shQuote(root)), stdout=TRUE)
    free_kib <- as.numeric(strsplit(trimws(tail(space,1L)), "[[:space:]]+")[[1L]][4L])
    if (!is.finite(free_kib) || free_kib < 26 * 1024^2)
      stop("Less than 26 GiB available before replicate ",i,". Free space and rerun.")
    run(c(opts,paste0("--replicate=",i)))
  }
  quit(status=0L)
}

if (adaptive) {
  source(file.path(here, "cli.R"))
  source(file.path(here, "data.R"))
  config <- s2_options("gls", entry, c("--model=adaptive", "--profile=full", "--study=paired",
    paste0("--data-root=", file.path(root, "study2-data")), paste0("--output=", gls)))
  folder <- function(i) s2_folder(config$output, i, "paired")
  # This is a resume command. Require complete frozen inputs before calling
  # s2_data so planning can only read and verify the archived datasets.
  inputs <- lapply(1:10, function(i) {
    manifest <- file.path(s2_folder(config$data_root, i, "paired"),
                          if (flat) "generation.rds" else "data.rds")
    if (!file.exists(manifest) || !identical(readRDS(manifest)$status, "complete"))
      stop("Missing complete frozen paired inputs: ", manifest)
    s2_data(config, i, "paired")
  })
  roster <- expand.grid(case = s2_cases("paired"), method = s2_methods("gls", "paired", TRUE),
                        stringsAsFactors = FALSE)
  job_paths <- function(i) {
    vapply(seq_len(nrow(roster)), function(j) file.path(s2_method_dir(config, i, folder(i),
      roster$case[j], roster$method[j]), "job.rds"), character(1))
  }
  status <- function(i) {
    jobs <- job_paths(i)
    finished <- logical(length(jobs))
    for (j in which(file.exists(jobs))) {
      job <- readRDS(jobs[j])
      key <- job$identity
      if (!identical(key$model, "adaptive") || !identical(key$profile, "full") ||
          !identical(key$case, roster$case[j]) || !identical(key$method, roster$method[j]) ||
          !identical(key$data, inputs[[i]]$hashes) || !identical(key$seed, inputs[[i]]$seed))
        stop("Incompatible adaptive fit identity: ", jobs[j])
      finished[j] <- identical(job$status, "complete")
    }
    path <- file.path(folder(i), "worker.rds")
    if (!file.exists(path)) return("missing")
    worker <- readRDS(path)
    if ((!is.null(worker$model) && !identical(worker$model, "adaptive")) ||
        !identical(worker$study, "paired") || !identical(worker$replicate, i) ||
        !identical(worker$data$identity, inputs[[i]]$identity) ||
        !identical(worker$data$hashes, inputs[[i]]$hashes))
      stop("Incompatible adaptive worker identity: ", path)
    if (identical(worker$status, "complete")) {
      scores <- worker$scores
      if (!is.data.frame(scores) || !all(c("case","method") %in% names(scores)) ||
          nrow(scores) != nrow(roster) || anyDuplicated(scores[c("case", "method")]) ||
          !setequal(paste(scores$case, scores$method), paste(roster$case, roster$method)))
        stop("Adaptive worker scores do not match the paired conditions and methods: ", path)
      if (!all(finished)) return("incomplete")
    }
    worker$status
  }
  records <- unlist(lapply(1:10, job_paths), use.names = FALSE)
  records <- records[file.exists(records)]
} else {
  folder <- function(i) if(flat) file.path(gls,sprintf("paired-rep-%03d",i)) else file.path(base,sprintf("rep-%03d",i),"paired")
  if (!flat && !all(dir.exists(c(base, file.path(root, "study2-data", "rolling-half"))))) stop("Study roots missing")
  status <- function(i) {
    f <- file.path(folder(i), "worker.rds")
    if (!file.exists(f)) return("missing")
    worker <- readRDS(f)
    if ((!is.null(worker$model) && !identical(worker$model, "vanilla")) ||
        any(startsWith(as.character(worker$scores$method), "adaptive_")))
      stop("A vanilla worker contains an incompatible model: ", f)
    profile <- worker$data$identity$profile
    if (!is.null(profile) && !identical(profile,"full")) stop("The full paired resume command found a ",profile," worker: ",f)
    worker$status
  }
  records <- if (flat) Sys.glob(file.path(public,"paired-*","rep-*","*","job.rds")) else
    Sys.glob(file.path(base,"rep-*","paired","fits","*","*","job.rds"))
  if (flat) records <- records[basename(dirname(records)) %in% c("static-physical","dynamic-physical","dynamic-constant")]
}
states <- vapply(1:10, status, "")
progress <- data.frame(replicate = 1:10, paired_GLS = states)
if (adaptive) names(progress)[2L] <- "adaptive_paired_GLS"
print(progress, row.names = FALSE)
pending <- which(states != "complete")
if (!length(pending)) quit()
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
stores <- if (!adaptive && !flat) file.path(dirname(records), "draw_store.rds") else character()
stores <- stores[file.exists(stores)]
if (length(stores)) {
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
for (i in pending) {
  if (action == "run") {
    # Budget a whole paired replicate plus temporary files, including retries.
    space <- system2("df", c("-Pk", shQuote(if (flat || adaptive) root else gls)), stdout = TRUE)
    free_kib <- as.numeric(strsplit(trimws(tail(space, 1)), "[[:space:]]+")[[1]][4])
    if (!is.finite(free_kib) || free_kib < 26 * 1024^2)
      stop("Less than 26 GiB available before replicate ", i, ". Free space and rerun.")
  }
  opts <- c("--vanilla", entry, paste0("--action=", action), "--profile=full",
            "--study=paired", paste0("--replicate=", i), "--workers=1", "--cores=4",
            "--dss-loss=mean_neg_log_prob", if (adaptive) "--model=adaptive",
            if (flat) paste0("--results-dir=", root) else
              c(paste0("--output=", if (action == "run") original else gls),
                paste0("--data-root=", file.path(root, "study2-data"))))
  rc <- system2(file.path(R.home("bin"), "Rscript"), vapply(opts, shQuote, ""))
  if (rc != 0L || (action == "run" && status(i) != "complete"))
    stop("Replicate ", i, " did not finish. Inspect ", file.path(folder(i), "worker.log"))
}
