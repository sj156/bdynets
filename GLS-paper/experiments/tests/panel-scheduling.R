# Direct Study 1 run plans, concurrent panels and reuse of saved four-chain fits.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
paper <- dirname(dirname(dirname(normalizePath(script))))

check_scheduling <- function() {
  tmp <- tempfile("Study 1 schedules ")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE))
  inputs <- file.path(tmp, "panels")
  parallel_output <- file.path(tmp, "parallel")
  serial_output <- file.path(tmp, "serial")

  drivers <- c(gls = "study1-gls.R", competitors = "study1-competitors.R")
  # Exercise the serial runner using the same driver, seed and source identities.
  direct <- file.path(tmp, "serial.R")
  writeLines(c('args <- commandArgs(TRUE)', 'entry <- args[1L]',
               'source(file.path(dirname(entry), "..", "experiments", "study.R"))',
               'serial_study_cli(1L, args[2L], entry, args[-(1:2)])'), direct)
  cli <- function(arm, output, ..., serial = FALSE, success = TRUE) {
    entry <- file.path(paper, "tools", drivers[[arm]])
    cmd <- if (serial) c(direct, entry, arm) else entry
    # The serial reference implements the independent baseline only.
    args <- c("--vanilla", cmd, "--profile=smoke", if (serial) "--seed=200426",
              if (arm=="gls" && !serial && !any(startsWith(c(...),"--model="))) "--model=vanilla",
              paste0("--output=", output), paste0("--data-root=", inputs), ...)
    log <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), shQuote(args),
                                   stdout = TRUE, stderr = TRUE,
      env = paste0(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                     "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS", "GOTO_NUM_THREADS"), "=1")))
    if (is.null(attr(log, "status")) != success) stop(paste(log, collapse = "\n"))
    log
  }

  detected <- unname(parallelly::availableCores(logical = FALSE))
  for (arm in names(drivers)) {
    plan <- cli(arm, parallel_output, "--action=plan", "--replicate=1:2", "--cores=12")
    default <- cli(arm, parallel_output, "--action=plan", "--replicate=1:2")
    expected_budget <- sprintf("Core budget: %d detected, 4 default cap, %d allocated", detected, min(detected, 4L))
    stopifnot(expected_budget %in% default)
    if (detected >= 12L) {
      expected <- if (arm == "gls") "3 datasets at once" else "4 datasets at once"
      stopifnot(any(grepl(expected, plan, fixed = TRUE)))
    }
    stopifnot(!dir.exists(parallel_output))
  }

  selection <- c("--scenario=T50-error0,T50-error25", "--replicate=1:2")
  cli("gls", inputs, "--action=data", selection, serial = TRUE)
  methods <- c(gls = "gls", competitors = "pooled-pnar")
  jobs <- function(output, method) {
    paths <- list.files(output, "^job[.]rds$", recursive = TRUE, full.names = TRUE)
    sort(paths[basename(dirname(paths)) == method])
  }
  for (arm in names(drivers)) {
    method <- methods[[arm]]
    reference_cap <- paste0("--cores=", if (arm == "gls") min(4L, detected) else 4L)
    run <- c("--action=run", paste0("--method=", method))
    cli(arm, parallel_output, run, "--scenario=T50-error0", "--replicate=1", reference_cap, serial = TRUE)
    completed <- jobs(parallel_output, method)
    stopifnot(length(completed) == 1L)
    completed_record <- tools::md5sum(completed)
    log <- cli(arm, parallel_output, run, selection, "--cores=12")
    summary <- grep("^Schedule:", log)
    starts <- grep("^Starting ", log)
    stopifnot(length(summary) == 1L, length(starts) > 0L, summary < min(starts),
              identical(completed_record, tools::md5sum(completed)))

    cli(arm, serial_output, run, selection, reference_cap, serial = TRUE)
    actual <- jobs(parallel_output, method)
    reference <- jobs(serial_output, method)
    stopifnot(length(actual) == 4L, identical(substring(actual, nchar(parallel_output) + 1L),
                                              substring(reference, nchar(serial_output) + 1L)))
    for (i in seq_along(actual)) {
      a <- readRDS(actual[i])
      b <- readRDS(reference[i])
      stopifnot(identical(a$status, "complete"), identical(a$fit_id, b$fit_id),
                identical(a$scores, b$scores))
    }

    if (arm == "gls") {
      # Recreate an interruption after chain completion and before scoring.
      fit_dir <- dirname(completed)
      fit <- readRDS(file.path(fit_dir, "fit.rds"))
      ids <- vapply(fit$chains, "[[", integer(1), "chain_id")
      scheduled_path <- file.path(dirname(setdiff(actual, completed)[1L]), "fit.rds")
      workers <- vapply(readRDS(scheduled_path)$chains, `[[`, integer(1), "worker_pid")
      stopifnot(identical(ids, 1:4), length(unique(workers)) <= min(4L, detected))
      chunks <- list.files(file.path(fit_dir, "checkpoint"), "^chunk-.*[.]rds$",
                           recursive = TRUE, full.names = TRUE)
      stopifnot(length(chunks) > 0L)
      original_chunks <- tools::md5sum(chunks)
      interrupted <- readRDS(completed)
      expected_scores <- interrupted$scores
      interrupted$status <- "running"
      saveRDS(interrupted, completed)
      unlink(file.path(fit_dir, c("fit.rds", "scored-posterior.rds")))
      cli(arm, parallel_output, run, "--scenario=T50-error0", "--replicate=1", "--cores=12")
      resumed <- readRDS(completed)
      stopifnot(identical(resumed$status, "complete"), identical(resumed$scores, expected_scores),
                identical(original_chunks, tools::md5sum(chunks)))
    }
    log <- cli(arm, parallel_output, run, selection, "--cores=12", "--seed=1", success = FALSE)
    stopifnot(any(grepl("Panel failed", log, fixed = TRUE)))
  }
  # Extending the archive must leave each completed reference job intact.
  originals <- jobs(parallel_output,"gls")
  before <- tools::md5sum(originals)
  cli("gls",parallel_output,"--action=run","--model=both",selection,"--cores=4")
  adaptive <- jobs(file.path(parallel_output,"adaptive"),"gls")
  stopifnot(length(adaptive)==4L,identical(before,tools::md5sum(originals)),
            all(vapply(adaptive,function(path) identical(readRDS(path)$status,"complete"),logical(1))))
  cli("competitors", parallel_output, "--action=report")
  provenance <- read.csv(file.path(parallel_output, "01-graph-error", "provenance.csv"))
  stopifnot(nrow(provenance) == 8L, setequal(provenance$method, unname(methods)),
            all(provenance$current_source_matches))
}

source(file.path(dirname(dirname(normalizePath(script))), "panel-schedule.R"))
stopifnot(panel_capacity("competitors", 40L, 300L, 40L)$slots == 40L,
          panel_capacity("gls", 40L, 300L, 40L)$slots == 10L,
          panel_capacity("competitors", 40L, 300L, 16L)$slots == 16L,
          panel_capacity("gls", 4L, 300L, 2L)$per_fit == 2L,
          panel_capacity("competitors", 4L, 300L, 2L)$slots == 2L)
check_scheduling()
cat("Both Study 1 arms passed panel scheduling, score parity, checkpoint and provenance checks.\n")
