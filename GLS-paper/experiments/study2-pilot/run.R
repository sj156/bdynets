# Inputs are immutable across M1-M6. Old Study 2 roots are never searched.
pilot_hash <- function(x) digest::digest(x, algo = "sha256")
pilot_file_hash <- function(file) digest::digest(file = file, algo = "sha256")

pilot_guard <- function(folder, min_free) {
  free <- ps::ps_disk_usage(folder)$available / 1024^3
  if (!is.finite(free) || free < min_free)
    stop("Disk guard paused work at ", round(free, 2), " GiB free in ", folder)
  invisible(free)
}

pilot_script_files <- function(here, scripts) {
  c(file.path(here, c("design.R", "fit.R", "metrics.R", "run.R")),
    file.path(scripts, c("generate_grid.R", "grid_forecast.R", "grid_recovery.R",
      "grid_static_kernel.R", "score_grid.R", "select_dss.R", "study_rank_one.R")),
    file.path(dirname(here), "study2", "metrics.R"))
}

pilot_source_hash <- function(here, scripts) {
  root <- dirname(dirname(dirname(here)))
  package <- file.path(root, "bdynets")
  files <- c(file.path(package, c("DESCRIPTION", "NAMESPACE")),
    list.files(file.path(package, c("R", "src", "inst")), recursive = TRUE, full.names = TRUE,
               pattern = "[.](R|h|hpp|c|cpp)$|^Makevars([.]win)?$"),
    pilot_script_files(here, scripts))
  # Exclude host paths, compiled objects and machine-specific R binaries.
  hashes <- vapply(files, pilot_file_hash, "", USE.NAMES = FALSE)
  pilot_hash(sort(hashes, method = "radix"))
}

pilot_runtime <- function(here, scripts) {
  package <- find.package("bdynets")
  files <- c(pilot_script_files(here, scripts),
    list.files(file.path(package, c("R", "libs")), recursive = TRUE, full.names = TRUE))
  list(source_hash = pilot_source_hash(here, scripts),
       code = setNames(vapply(files, pilot_file_hash, "", USE.NAMES = FALSE), basename(files)),
       R = R.version.string, platform = R.version$platform, rng = RNGkind(),
       packages = vapply(c("bdynets", "posterior", "BayesLogit", "Rcpp"),
                         function(p) as.character(packageVersion(p)), ""))
}

pilot_plan <- function(profile, reps, cases, models) {
  plan <- expand.grid(model = models, case_id = cases, replicate = reps,
                      stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  plan$profile <- profile
  plan$status <- "pending"
  plan
}

pilot_path <- function(root, row) {
  file.path(root, row$case_id, sprintf("rep-%03d", row$replicate))
}

pilot_data <- function(config, rep, cases) {
  root <- config$data
  lock <- s2_lock(file.path(root, sprintf("rep-%03d.lock", rep)), wait = TRUE)
  on.exit(filelock::unlock(lock))
  panels <- NULL
  for (case in cases) {
    path <- file.path(root, case, sprintf("rep-%03d", rep), "data.rds")
    if (!file.exists(path)) {
      if (is.null(panels)) panels <- pilot_panels(rep, config$scripts)
      input <- panels[[case]]
      s2_save(list(design = config$design, hash = pilot_hash(input), input = input), path)
    }
    pilot_input(config, list(case_id = case, replicate = rep))
  }
}

pilot_input <- function(config, row) {
  path <- file.path(pilot_path(config$data, row), "data.rds")
  saved <- readRDS(path)
  if (!identical(saved$design, config$design) ||
      !identical(saved$hash, pilot_hash(saved$input)) ||
      !identical(saved$input$case_id, row$case_id) ||
      !identical(saved$input$metadata$replicate, row$replicate))
    stop("Changed or mismatched pilot input at ", path)
  saved
}

pilot_id <- function(config, row, hash) {
  list(replicate = row$replicate, case_id = row$case_id, model = row$model,
    backend = "cpp", count_model = bdynets:::.gls_launcher_model(), selection=bdynets:::.gls_launcher_selection(),
    profile = config$profile, panel_hash = hash, runtime = config$runtime,
    checkpoint_every = config$every, retention = config$retention)
}

pilot_read <- function(folder, identity, job = readRDS(file.path(folder, "job.rds"))) {
  if (!identical(job$identity, identity) || !job$status %in% c("failed", "running", "complete"))
    stop("Incompatible run identity in ", folder, ". Choose a fresh output root.")
  if (job$status != "complete") return(NULL)
  path <- file.path(folder, "result.rds")
  if (!identical(job$hash, pilot_file_hash(path))) stop("Compact result checksum mismatch in ", folder)
  result <- readRDS(path)
  if (!identical(result[names(identity)], identity) || nrow(result$links) != 552L ||
      nrow(result$metrics) != 1L || nrow(result$chains) != 4L ||
      !nrow(result$diagnostics) || length(result$indices) != 4L ||
      !all(is.finite(unlist(result$metrics[c("trajectory_RMSE_active", "trajectory_RMSE_inactive",
        "count_MAE", "intensity_RMSE", "active_AP", if (identical(identity$selection,"amplitude")) "amplitude_F1" else "dss_F1")]))))
    stop("Incomplete pilot result in ", folder)
  result
}

pilot_job <- function(row, config) {
  folder <- file.path(pilot_path(config$output, row), row$model)
  lock <- s2_lock(file.path(folder, "job.lock"))
  on.exit(filelock::unlock(lock))
  saved <- pilot_input(config, row)
  identity <- pilot_id(config, row, saved$hash)
  path <- file.path(folder, "job.rds")
  compact <- file.path(folder, "result.rds")
  checkpoint <- file.path(folder, "checkpoints")
  result <- NULL
  if (file.exists(path)) {
    job <- readRDS(path)
    result <- pilot_read(folder, identity, job)
  } else if (file.exists(compact) || dir.exists(checkpoint)) {
    stop("Unrecognized files in ", folder)
  }
  if (is.null(result)) {
    pilot_guard(folder, config$min_free)
    job <- list(identity = identity, status = "running", started = Sys.time())
    s2_save(job, path)
    result <- tryCatch({
      dir.create(checkpoint, showWarnings = FALSE)
      fit <- pilot_fit(saved$input, row$model, config$profile, config$scripts,
                       checkpoint, identity, config$chain_cores, config$every, config$min_free)
      warnings <- character()
      scores <- withCallingHandlers(pilot_score(saved$input, fit, config$scripts),
        warning = function(w) {
          warnings <<- c(warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        })
      if (length(warnings)) message("Scoring warnings in ", folder, ": ",
        paste(unique(warnings), collapse = " / "))
      value <- c(identity, scores, list(indices = lapply(fit$chains, `[[`, "draw_chunks"),
        warnings = table(warnings), configuration = fit$control,
        wall_seconds = as.numeric(difftime(Sys.time(), job$started, units = "secs"))))
      s2_save(value, compact)
      job$status <- "complete"
      job$hash <- pilot_file_hash(compact)
      job$finished <- Sys.time()
      verified <- pilot_read(folder, identity, job)
      if (!identical(verified, value)) stop("Compact result failed readback.")
      s2_save(job, path)
      verified
    }, error = function(e) {
      job$status <- "failed"
      job$error <- conditionMessage(e)
      s2_save(job, path)
      stop(e)
    })
  }
  if (config$retention == "compact")
    getFromNamespace(".gls_study_retire_chunks", "bdynets")(
      checkpoint, compact, job$hash, result$indices)
  message("Verified ", folder)
  invisible(TRUE)
}

pilot_collect <- function(config, plan) {
  results <- vector("list", nrow(plan))
  for (i in seq_len(nrow(plan))) {
    row <- plan[i, ]
    folder <- file.path(pilot_path(config$output, row), row$model)
    file <- file.path(folder, "job.rds")
    if (!file.exists(file)) next
    job <- readRDS(file)
    saved <- pilot_input(config, row)
    id <- pilot_id(config, row, saved$hash)
    results[i] <- list(pilot_read(folder, id, job))
    plan$status[i] <- job$status
  }
  output <- file.path(config$output, "reports")
  tables <- pilot_report(plan, results, output)
  links <- lapply(Filter(Negate(is.null), results), function(z)
    data.frame(profile = z$profile, replicate = z$replicate, case_id = z$case_id,
      model = z$model, panel_hash = z$panel_hash, z$links))
  bdynets::bdynets_atomic_write(file.path(output, "links_by_replicate.csv"), function(path)
    write.csv(if (length(links)) do.call(rbind, links) else data.frame(), path, row.names = FALSE))
  invisible(tables)
}
