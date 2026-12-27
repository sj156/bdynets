# Each worker owns one replicate and subsection. Its methods run sequentially.
s2_tasks <- function(config) {
  tasks <- expand.grid(replicate = config$reps, study = config$studies, stringsAsFactors = FALSE)
  tasks$cases <- vapply(tasks$study, function(s) length(s2_cases(s, config$profile)), integer(1))
  tasks$methods <- vapply(tasks$study, function(s) length(s2_selected(config, s)), integer(1))
  tasks$jobs <- tasks$cases * tasks$methods
  tasks[tasks$methods > 0L, , drop = FALSE]
}
s2_capacity <- function(config, n) {
  detected <- if (requireNamespace("parallelly", quietly = TRUE))
    unname(parallelly::availableCores(logical = FALSE)) else parallel::detectCores(logical = FALSE)
  if (!is.finite(detected)) detected <- 1L
  budget <- min(detected, config$cores)
  chains <- if (config$profile == "full") 4L else 3L
  per <- if (config$group == "gls" && config$action != "data") min(chains, budget) else 1L
  if (config$profile == "smoke" && identical(config$studies, "signal")) per <- 1L
  list(detected = detected, budget = budget, per = per, slots = min(n, config$workers, budget %/% per))
}
s2_plan <- function(config, tasks, cap) {
  counts <- c(new = 0L, incomplete = 0L, complete = 0L)
  for (i in seq_len(nrow(tasks))) {
    task <- tasks[i, ]; out <- s2_folder(config$output, task$replicate, task$study)
    if (!s2_flat(config) && config$group == "gls" && task$study == "signal") {
      record <- file.path(out, s2_selected(config, "signal"), "job.rds")
      state <- if (!file.exists(record)) "new" else
        if (readRDS(record)$status == "complete") "complete" else "incomplete"
      counts[state] <- counts[state] + task$jobs
    } else for (id in s2_cases(task$study, config$profile)) for (method in s2_selected(config, task$study)) {
      record <- file.path(s2_method_dir(config,task$replicate,out,id,method),"job.rds")
      state <- if (!file.exists(record)) "new" else
        if (readRDS(record)$status == "complete") "complete" else "incomplete"
      counts[state] <- counts[state] + 1L
    }
  }
  cat(sprintf("Study 2 / %s / %s\n", if (isTRUE(config$adaptive)) "adaptive GLS" else config$group, config$profile))
  for (s in config$studies) cat(sprintf("Section %s: %d conditions x %d replicates x %d fitted methods\n",
    if (s == "signal") "5.1" else "5.2", length(s2_cases(s, config$profile)), length(config$reps),
    length(s2_selected(config, s))))
  cat(sprintf("Replicate IDs: %s\nShared condition panels: %d\nWorker tasks: %d\nMethod fits: %d\n",
      paste(config$reps, collapse = ","), sum(tasks$cases), nrow(tasks), sum(tasks$jobs)),
    sprintf("Fit records: %d new, %d incomplete, %d complete (verified on reuse)\n",
      counts["new"], counts["incomplete"], counts["complete"]),
    sprintf("CPU cores: %d available, %d requested, %d allocated\n", cap$detected, config$cores, cap$budget),
    sprintf("Schedule: %d datasets concurrently x up to %d %s = up to %d active compute cores; %d reserved\n",
      cap$slots, cap$per, if (config$group == "gls" && config$action != "data") "chain workers" else "worker",
      cap$slots * cap$per, cap$budget - cap$slots * cap$per),
    "BLAS, OpenMP and torch threads per worker: 1\n",
    if (config$group == "gls") sprintf("Count model: %s, selection: %s\n", bdynets:::.gls_launcher_model(), bdynets:::.gls_launcher_selection()),
    if (config$group == "gls" && config$profile == "full") "MCMC: 4 chains, 15000 iterations, 5000 warm-up, thin=1; 10000 retained draws per chain\n",
    if (config$group == "gls" && config$profile == "smoke")
      "Smoke MCMC: 5.1 one chain, 14 iterations / 7 warm-up; 5.2 three chains, 40 / 20; thin=1\n",
    sprintf("Data: %s\nOutput: %s\n", config$data_root, config$output), sep = "")
  invisible(counts)
}
s2_worker <- function(config, rep, study) {
  Sys.setenv(GLS_GRID_WORKERS_PER_RUN = as.character(config$per))
  # Delegated grid fits have independent method directories. Their original
  # replicate may already contain finished fits on the exporting machine.
  single <- config$single_fit
  if (!is.null(single)) {
    stopifnot(s2_flat(config), config$group=="gls", config$adaptive,
              config$profile=="full", config$action=="run", config$per==4L,
              single$case %in% s2_cases(study), single$method %in% s2_selected(config,study))
    manifest <- file.path(s2_folder(config$data_root,rep,study),"generation.rds")
    if (!file.exists(manifest) || !identical(readRDS(manifest)$status,"complete"))
      stop("Missing frozen grid inputs: ",manifest)
  }
  meta <- s2_data(config, rep, study)
  if (config$action == "data" || meta$status != "complete") return(invisible(meta))
  folder <- s2_folder(config$output, rep, study)
  if (!is.null(single))
    return(s2_gls(config,rep,study,meta,folder,single$case,single$method))
  lock <- s2_lock(file.path(folder, "worker.lock")); on.exit(filelock::unlock(lock))
  record <- list(status = "running", started = Sys.time(), study = study, replicate = rep, data = meta)
  if (isTRUE(config$adaptive)) record$model <- "adaptive"
  s2_save(record, file.path(folder, "worker.rds"))
  tryCatch({
    record$scores <- if (config$group == "gls") s2_gls(config, rep, study, meta, folder) else
      s2_competitors(config, rep, study, meta, folder)
    # Include previously completed methods when a selected subset was run.
    if (config$group == "competitors") {
      if (s2_flat(config)) {
        files <- unlist(lapply(s2_cases(study,config$profile),function(id)
          vapply(s2_methods("competitors",study),function(m)
            file.path(s2_method_dir(config,rep,folder,id,m),"job.rds"),character(1))))
        files <- files[file.exists(files)]
      } else files <- list.files(file.path(folder,"benchmarks"), "^job[.]rds$",recursive=TRUE,full.names=TRUE)
      records <- lapply(files, readRDS)
      complete <- Filter(function(x) identical(x$status, "complete") &&
        identical(x$identity$data, meta$hashes) && identical(x$identity$runtime, config$runtime), records)
      record$scores <- s2_bind(lapply(complete, function(x) x$value))
    }
    record$status <- "complete"
    record$elapsed_seconds <- as.numeric(difftime(Sys.time(), record$started, units = "secs"))
    s2_save(record, file.path(folder, "worker.rds"))
  }, error = function(e) {
    record$status <- "failed"; record$error <- conditionMessage(e)
    s2_save(record, file.path(folder, "worker.rds")); stop(e)
  })
}
s2_schedule <- function(config, tasks, cap) {
  if (!nrow(tasks)) stop("No tasks selected.")
  queue <- tempfile("study2-tasks-"); dir.create(queue); children <- list()
  on.exit({
    for (child in children) if (child$is_alive()) try(child$kill_tree(), silent = TRUE)
    unlink(queue, recursive = TRUE)
  })
  env <- Sys.getenv()
  env[c("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
        "BLIS_NUM_THREADS", "GOTO_NUM_THREADS")] <- "1"
  env["R_LIBS"] <- paste(.libPaths(), collapse = .Platform$path.sep)
  exe <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  config$per <- cap$per; next_task <- 1L
  repeat {
    active <- which(vapply(children, function(p) p$is_alive(), logical(1)))
    for (i in seq_along(children)) {
      status <- children[[i]]$get_exit_status()
      if (!is.null(status) && status != 0L) stop("Task failed. See worker.log in ", config$output)
    }
    while (length(active) < cap$slots && next_task <= nrow(tasks)) {
      task <- tasks[next_task, ]; out <- s2_folder(config$output, task$replicate, task$study)
      if (all(c("case","method") %in% names(task))) {
        config$single_fit <- task[c("case","method")]
        out <- s2_method_dir(config,task$replicate,out,task$case,task$method)
      }
      dir.create(out, recursive = TRUE, showWarnings = FALSE)
      path <- file.path(queue, paste0(next_task, ".rds"))
      saveRDS(list(config = config, replicate = task$replicate, study = task$study), path)
      message(sprintf("[%d/%d] %s replicate %d", next_task, nrow(tasks), task$study, task$replicate))
      children[[next_task]] <- processx::process$new(exe,
        c("--vanilla", config$entry, paste0("--task=", path)), env = env,
        stdout = file.path(out, "worker.log"), stderr = "2>&1", cleanup_tree = TRUE)
      active <- c(active, next_task); next_task <- next_task + 1L
    }
    if (!length(active) && next_task > nrow(tasks)) break
    children[[active[1L]]]$wait(timeout = 150L)
  }
}
