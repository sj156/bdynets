# Rscript --vanilla run.R --action=plan
# Run one model at a time, with eight single-threaded workers per model.
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1,
           MKL_NUM_THREADS = 1, BLIS_NUM_THREADS = 1)
options(warn = 1)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- dirname(normalizePath(script, mustWork = TRUE))
modules <- c("engine.R", "design.R", "panels.R", "diagnostics.R", "forecast.R")
for (name in modules) source(file.path(root, name))
options(mc.cores = workers, width = 120L)

publish <- function(x, path, csv = FALSE) {
  tmp <- tempfile(".pending-", dirname(path))
  on.exit(unlink(tmp))
  if (csv) write.csv(x, tmp, row.names = FALSE) else saveRDS(x, tmp)
  if (!file.rename(tmp, path)) stop("Could not publish ", path)
}

# Include scripts from the earlier study that are actually used here. Exclude
# queue order so a single interrupted job can be resumed independently.
source_hash <- function() {
  files <- c("run.R", modules, file.path("..", "four-models",
              c("setup.R", "diagnostics.R", "metrics.R", "stream.R")))
  hash_object(vapply(file.path(root, files), file_sha, "", USE.NAMES = FALSE))
}

job_config <- function(job, d, scripts) {
  list(panel = job$panel, profile = job$profile, method = job$method,
       folder = job$folder, lag_lower = job$lag_lower, level_lower = job$level_lower,
       warmup = job$warmup, retained = job$retained, chains = workers,
       checkpoint = job$checkpoint, forecast_ids = forecast_ids(job),
       seed = forecast_seed, scripts = scripts, package = engine_hash, data = d$sha256)
}

hashes <- function(folder, files) {
  setNames(vapply(file.path(folder, files), file_sha, "", USE.NAMES = FALSE), files)
}

# The receipt is published only after diagnostics, predictions and scores.
# Check posterior chunks against the sampler's own immutable index.
read_result <- function(folder, config) {
  r <- readRDS(file.path(folder, "receipt.rds"))
  if (!identical(r$config, config) || !identical(r$files, hashes(folder, names(r$files))))
    stop("Saved results conflict with the requested job or have changed in ", folder)
  fit <- readRDS(file.path(folder, "fit.rds"))
  for (chain in fit$chains) {
    z <- chain$draw_chunks
    if (!identical(unname(tools::md5sum(file.path(fit$draw_store$path, z$files))), z$hashes))
      stop("Missing or changed posterior draws in ", folder)
  }
  verify_forecast(folder)
  readRDS(file.path(folder, "result.rds"))
}

run_job <- function(job, d, config, cfg, engine) {
  folder <- job$folder
  dir.create(dirname(folder), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(file.path(folder, "receipt.rds"))) {
    message("Checking completed results in ", folder)
    return(read_result(folder, config))
  }
  storage(job, enforce = TRUE)
  dir.create(folder, showWarnings = FALSE)
  manifest <- file.path(folder, "config.rds")
  spec <- list(config = config, control = cfg, engine = engine)
  if (file.exists(manifest)) {
    if (!identical(readRDS(manifest), spec))
      stop("Configuration changed. Use the original code and runtime to resume ", folder)
  } else {
    if (length(list.files(folder, all.files = TRUE, no.. = TRUE)))
      stop("Refusing to mix results in ", folder)
    publish(spec, manifest)
  }

  store <- file.path(folder, "checkpoints")
  resume <- file.exists(file.path(store, "run.rds"))
  message(format(Sys.time()), if (resume) " Resuming " else " Starting ", folder,
          " with ", workers, " chains and ", cfg$n_iter, " sweeps each")
  f <- do.call(bdynets::gls_fit_adaptive, c(list(
    Y = d$Y, graph = d$graph, covariates = d$Q, train_rows = d$tr, control = cfg,
    max_workers = workers, checkpoint_dir = store, checkpoint_every = job$checkpoint,
    resume = resume), d$extra))
  stopifnot(identical(cfg, f$control), length(f$chains) == workers,
            length(unique(vapply(f$chains, "[[", 0, "worker_pid"))) == workers,
            all(vapply(f$chains, function(x) x$draw_chunks$n_saved == job$retained, TRUE)))
  publish(f, file.path(folder, "fit.rds"))
  message(format(Sys.time()), " Checking posterior draws and chain mixing")
  diag <- run_diagnostics(f, folder, workers)
  if (nzchar(diag$notes)) message("Diagnostic flags for ", job$method, " — ", diag$notes)
  message(format(Sys.time()), " Computing one-step forecasts")
  perf <- run_forecast(f, d, config$forecast_ids, config$seed, workers, folder)
  stopifnot(perf$n == job$valid, perf$origins == job$origins, perf$draws == job$forecasts)
  result <- cbind(job[c("panel", "profile", "method", "chains", "warmup", "retained",
                        "lag_lower", "level_lower")], diag, perf)
  rownames(result) <- NULL
  publish(result, file.path(folder, "result.rds"))
  publish(result, file.path(folder, "result.csv"), csv = TRUE)
  states <- file.path("checkpoints", sprintf("chain-%04d", seq_len(workers)),
                      sprintf("state-%010d.rds", cfg$n_iter))
  files <- c("config.rds", "checkpoints/run.rds", states, "fit.rds", .diagnostic_files(f),
             "forecast.receipt", "result.rds", "result.csv")
  publish(list(config = config, files = hashes(folder, files)), file.path(folder, "receipt.rds"))
  message(format(Sys.time()), " Completed ", folder)
  result
}

output_path <- function(path, create) {
  if (!dir.exists(path) && create) {
    if (!dir.exists(dirname(path))) stop("Parent directory is missing. Check the mount for ", path)
    if (!dir.create(path)) stop("Cannot create ", path)
  }
  normalizePath(path, mustWork = TRUE)
}

main <- function(opt) {
  compute <- opt$action %in% c("check", "run")
  if (opt$action != "plan") {
    opt$output <- output_path(opt$output, compute)
    opt$storage <- output_path(opt$storage, compute)
  }
  check_archive(root)
  data <- lapply(setNames(opt$panels, opt$panels), load_panel, root = root)
  jobs <- schedule(opt, data)
  print(jobs[c("panel", "profile", "method", "chains", "warmup", "retained",
               "forecasts", "sites", "train", "origins", "valid")], row.names = FALSE)
  message("Lag grid from ", opt$lag_lower, " and level grid from ", opt$level_lower,
          ", each to 0.99 by 0.01. Job storage at ", opt$storage)
  if (opt$action == "plan") return(invisible(jobs))
  scripts <- source_hash()
  if (compute) {
    if (.Platform$OS.type != "unix") stop("Use macOS or Linux for the forked application workers.")
    storage(jobs)
    engine <- load_engine(root, opt$output)
    if (bdynets:::.agls_worker_count(workers, workers) != workers)
      stop("Eight worker cores are required. Check the CPU allocation.")
    controls <- lapply(seq_len(nrow(jobs)), function(i) control(jobs[i, ]))
    if (opt$action == "check") {
      message("Inputs, library, model controls and worker allocation verified. No sampling started.")
      return(invisible(jobs))
    }
  }

  label <- paste(opt$profile, paste(opt$panels, collapse = "-"),
                 paste(opt$methods, collapse = "-"), round(opt$lag_lower*100),
                 round(opt$level_lower*100), sep = "_")
  reports <- file.path(opt$output, "reports")
  dir.create(reports, showWarnings = FALSE)
  summary <- file.path(reports, paste0(label, ".csv"))
  results <- vector("list", nrow(jobs))
  # Guard the entire panel, including diagnostics and prediction, across
  # separate invocations selecting different methods in the same store.
  lock <- NULL
  on.exit(if (!is.null(lock)) filelock::unlock(lock))
  for (i in seq_len(nrow(jobs))) {
    job <- jobs[i, ]
    d <- data[[job$panel]]
    config <- job_config(job, d, scripts)
    if (compute) {
      if (i == 1L || job$panel != jobs$panel[i - 1L]) {
        if (!is.null(lock)) filelock::unlock(lock)
        lock <- filelock::lock(file.path(job$base, paste0(job$panel, ".lock")), timeout = 0)
        if (is.null(lock)) stop("Another process is running ", job$panel, " in ", job$base)
      }
      results[[i]] <- run_job(job, d, config, controls[[i]], engine)
    } else if (file.exists(file.path(job$folder, "receipt.rds"))) {
      results[[i]] <- read_result(job$folder, config)
    } else {
      message("Pending or incomplete job at ", job$folder)
      next
    }
    if (compute) publish(do.call(rbind, results), summary, csv = TRUE)
    gc(verbose = FALSE)
  }
  if (any(lengths(results) > 0L)) {
    if (!compute) publish(do.call(rbind, results), summary, csv = TRUE)
    message("Scores and diagnostics at ", summary)
  }
  message(format(Sys.time()), " Verified ", sum(lengths(results) > 0L), " of ", nrow(jobs), " jobs")
}

main(arguments(commandArgs(TRUE)))
