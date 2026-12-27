# Each queue belongs to one invocation. Scientific outputs and checkpoints are
# locked by the fitting workflow and survive the loss of this temporary queue.
claim_panel <- function(queue, total) {
  lock <- filelock::lock(file.path(queue, "queue.lock"))
  on.exit(filelock::unlock(lock))
  cursor <- file.path(queue, "next.rds")
  i <- readRDS(cursor)
  if (i <= total) saveRDS(i + 1L, cursor)
  i
}

run_panel_worker <- function(queue, shared, study, arm, entry) {
  batch <- readRDS(file.path(queue, "plan.rds"))
  stopifnot(identical(batch$entry, entry))
  # Apply the fit prior only within this invocation's dedicated worker process.
  previous <- options(bdynets.study1.discount_grid = batch$discount_grid,
                      bdynets.study.baseline_pooling = batch$baseline_pooling)
  on.exit(options(previous), add = TRUE)
  runtime <- experiment_runtime()
  if (identical(batch$baseline_pooling, "adaptive")) runtime$baseline_pooling <- "adaptive"
  sources <- c("study.R", file.path("..", "tools", basename(entry)))
  if (identical(batch$baseline_pooling, "adaptive"))
    sources <- c(sources, "panel-schedule.R")
  repeat {
    i <- claim_panel(queue, nrow(batch$panels))
    if (i > nrow(batch$panels)) break
    panel <- batch$panels[i, ]
    label <- sprintf("%s / replicate %d", panel$scenario, panel$replicate)
    message("Starting ", label)
    flags <- c(batch$flags, paste0("--scenario=", panel$scenario), paste0("--replicate=", panel$replicate))
    tryCatch(run_experiment(study_cases[study], batch$action, flags, source_dir = shared,
                            runtime = runtime, fit_sources = sources),
             error = function(e) stop(label, ": ", conditionMessage(e), call. = FALSE))
  }
}

panel_capacity <- function(arm, cores, n_panels, detected = unname(parallelly::availableCores(logical = FALSE))) {
  budget <- min(detected, cores)
  per_fit <- if (arm == "gls") min(budget, 4L) else 1L
  list(detected = detected, budget = budget, per_fit = per_fit, slots = min(n_panels, budget %/% per_fit))
}

schedule_panels <- function(shared, study, arm, entry, action, args) {
  flags <- args[!startsWith(args, "--action=")]
  discount_flags <- grepl("^--discount-(grid|range)=", flags)
  grid <- if (study == 1L && arm == "gls") study1_parse_discounts(flags[discount_flags])
  flags <- flags[!discount_flags]
  opt <- cli_options(flags)
  get <- function(key, default) if (key %in% names(opt)) opt[[key]] else default
  profile <- match.arg(get("profile", "full"), c("full", "pilot", "smoke"))
  case <- study_cases[study]
  spec <- experiment_catalog[[case]]
  conditions <- study_scenarios(spec, get("scenario", "all"))
  reps <- study_replicates(get("replicate", NULL), profile)
  generating <- action == "data"
  if (generating && "method" %in% names(opt)) stop("The shared generator takes no --method")
  methods <- if (!generating) choose_names(get("method", "all"), spec$arms[[arm]])
  panels <- expand.grid(replicate = reps, scenario = conditions, stringsAsFactors = FALSE)
  cores <- whole_number(get("cores", if (study == 2L) "12" else "4"))
  capacity <- panel_capacity(if (generating) "data" else arm, cores, nrow(panels))
  slots <- capacity$slots
  active_per_fit <- capacity$per_fit
  # Keep the original worker budget in the fit identity. Competitor fits
  # are single-threaded for any value of this historical sampler option.
  fit_cores <- if (arm == "gls") active_per_fit else min(4L, cores)
  if (study == 2L && action != "plan" && !"output" %in% names(opt))
    stop("Supply --output as an absolute results directory")
  output <- path.expand(get("output", file.path(dirname(shared), "results")))
  data <- path.expand(get("data-root", output))
  absolute <- function(path) grepl("^(/|[A-Za-z]:[/\\\\])", path)
  if (!absolute(output) || !absolute(data)) stop("--output and --data-root must be absolute")
  panel_dirs <- study_rep_path(case, panels$scenario, panels$replicate)
  inputs <- file.path(study_case_root(data,case), panel_dirs)
  panel_files <- study_input(inputs,case,panels$scenario)
  info_files <- file.path(inputs, "panel-info.rds")
  if (study == 1L && !generating) {
    case_dir <- study_case_root(data, case)
    if (!all(file.exists(c(panel_files, info_files, file.path(case_dir, "panels.csv"))))) {
      data_flags <- flags[grepl("^--(profile|seed|replicate|scenario)=", flags)]
      serial_study_cli(study, arm, entry, c("--action=data", data_flags, paste0("--output=", data)))
    } else if (action == "plan") {
      # Completed inputs can be mounted read-only. Fits perform these checks
      # in the worker; a plan has no worker and verifies the selected inputs here.
      config <- readRDS(file.path(case_dir, "config.rds"))
      seed <- whole_number(get("seed", "200425"), 50000000)
      if (!identical(config$case, case) || !identical(config$seed, seed) ||
          !identical(config$profile, profile)) stop("Requested case, profile or seed differs from the shared dataset")
      for (i in seq_len(nrow(panels))) {
        scenario <- panels$scenario[i]
        rep <- panels$replicate[i]
        files <- spec$optional_sources[[scenario]]
        check_panel_info(info_files[i], panel_files[i], case, scenario, rep,
                         experiment_panel_seed(case, profile, rep, seed), profile,
                         if (length(files)) experiment_source_digest(shared, files))
      }
    }
  }
  if (!generating) {
    saved <- unlist(lapply(methods, function(m) file.path(study_case_root(output,case),panel_dirs,m,"job.rds")), use.names = FALSE)
    saved <- saved[file.exists(saved)]
    status <- vapply(saved, function(path) readRDS(path)$status, character(1))
    jobs <- nrow(panels) * length(methods)
    if (arm == "gls") chain <- experiment_chain_schedule(case, profile)
    cat(sprintf("Study %d / %s / %s\n", study, arm, profile),
        sprintf("Conditions: %s\n", paste(conditions, collapse = ", ")),
        sprintf("Replicate IDs: %s\n", paste(reps, collapse = ", ")),
        sprintf("Methods: %s\n", paste(methods, collapse = ", ")),
        if (arm == "gls") sprintf("Count model: %s, selection: %s\n", bdynets:::.gls_launcher_model(), bdynets:::.gls_launcher_selection()),
        if (arm == "gls") sprintf("MCMC: %d chains, %d iterations per chain including %d warmup, thin=%d, %d retained per chain\n",
            chain$n_chains, chain$n_iter, chain$burn_mcmc, chain$thin, (chain$n_iter - chain$burn_mcmc) %/% chain$thin),
        if (!is.null(grid)) sprintf("Discount grid (equal prior mass): %s\n",
                                  paste(format(grid, digits = 12, trim = TRUE), collapse = ", ")),
        sprintf("Shared panels: %d\nMethod jobs: %d\n", nrow(panels), jobs),
        sprintf("Fit records: %d new, %d incomplete, %d complete (checked before reuse)\n",
                jobs - length(status), sum(status != "complete"), sum(status == "complete")),
        sep = "")
  } else {
    cat(sprintf("Study %d / generating %d shared panels\n", study, nrow(panels)))
  }
  cat(sprintf("Core budget: %d detected, %d %s, %d allocated\n", capacity$detected, cores,
              if ("cores" %in% names(opt)) "requested" else "default cap", capacity$budget),
      sprintf("Schedule: up to %d %s at once, %d %s per dataset (%d of %d allocated cores)\n",
              slots, if (slots == 1L) "dataset" else "datasets", active_per_fit,
              if (generating) "generator worker" else if (arm == "competitors") "competitor worker" else if (active_per_fit == 1L) "chain worker" else "chain workers",
              slots * active_per_fit, capacity$budget),
      sprintf("Panel directory: %s\nFit directory: %s\n", study_case_root(data, case), study_case_root(output, case)),
      sep = "")
  flush.console()
  if (action == "plan") return(invisible(NULL))
  missing <- !file.exists(panel_files) | !file.exists(info_files)
  if (!generating && any(missing)) stop("Generate the shared panels first: ", inputs[which(missing)[1L]], call. = FALSE)
  if (!requireNamespace("processx", quietly = TRUE))
    stop("Run GLS-paper/setup_environment.R to install processx for scheduling.", call. = FALSE)
  queue <- tempfile(sprintf("study%d-panels-", study))
  dir.create(queue)
  children <- list()
  on.exit({
    for (p in children) if (p$is_alive()) try(p$kill_tree(), silent = TRUE)
    unlink(queue, recursive = TRUE)
  })
  pass <- flags[!grepl("^--(cores|output|scenario|replicate|method|profile)=", flags)]
  pass <- c(pass, paste0("--output=", output), paste0("--cores=", fit_cores),
            if (!generating) paste0("--method=", paste(methods, collapse = ",")), paste0("--profile=", profile))
  saveRDS(list(action = if (generating) "generate" else "fit", entry = entry, flags = pass, panels = panels, discount_grid = grid,
               baseline_pooling = getOption("bdynets.study.baseline_pooling")),
          file.path(queue, "plan.rds"))
  saveRDS(1L, file.path(queue, "next.rds"))
  env <- Sys.getenv()
  env[c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
        "BLIS_NUM_THREADS", "GOTO_NUM_THREADS")] <- "1"
  env["R_LIBS"] <- paste(.libPaths(), collapse = .Platform$path.sep)
  env[sprintf("BDYNETS_STUDY%d_QUEUE", study)] <- queue
  for (i in seq_len(slots)) {
    children[[i]] <- processx::process$new(file.path(R.home("bin"), "Rscript"),
      c("--vanilla", entry, args), env = env, stdout = "", stderr = "", cleanup_tree = TRUE)
  }
  repeat {
    codes <- vapply(children, function(p) {
      status <- p$get_exit_status()
      if (is.null(status)) NA_integer_ else status
    }, integer(1))
    if (any(codes != 0L, na.rm = TRUE)) stop("Panel failed; see the worker error above.", call. = FALSE)
    active <- which(is.na(codes))
    if (!length(active)) break
    children[[active[1L]]]$wait(timeout = 150L)
  }
  if (generating) write_panel_manifest(study_case_root(data, case), study_scenarios(spec))
  invisible(NULL)
}
