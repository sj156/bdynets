# Both groups regenerate the same frozen inputs, including the redraw sequence.
s2_seed <- function(study, rep, attempt = 1L)
  as.integer(c(signal = 20261011, paired = 20261130)[[study]] + (rep - 1 + 50 * (attempt - 1)) * 100003)
s2_data <- function(config, rep, study) {
  job <- s2_folder(config$data_root, rep, study)
  lock <- s2_lock(file.path(job, "data.lock"), wait = TRUE)
  on.exit(filelock::unlock(lock))
  path <- file.path(job, "data.rds")
  identity <- list(split_design = "rolling-half", study = study, replicate = rep, profile = config$profile,
                   runtime = config$runtime, policy = config$unstable)
  history <- list()
  if (file.exists(path)) {
    meta <- readRDS(path)
    if (!identical(meta$identity, identity)) stop("Frozen data settings differ: ", job)
    history <- meta$history
    if (meta$status == "complete") {
      if (!identical(meta$hashes, s2_hash(setNames(file.path(job, "results", names(meta$hashes)), names(meta$hashes)))))
        stop("Frozen inputs changed: ", job)
      return(meta)
    }
    if (config$unstable == "record") return(meta)
  }
  repeat {
    attempt <- length(history) + 1L; seed <- s2_seed(study, rep, attempt)
    if (is.na(seed) || seed > 2100000000) stop("Reserved generation seeds exhausted.")
    stage <- tempfile("inputs-", tmpdir = job); dir.create(stage)
    target <- file.path(dirname(config$here), "directed-grid")
    message(sprintf("[%03d %s] generating seed %d", rep, study, seed))
    result <- tryCatch({
      env <- new.env(parent = globalenv())
      if (study == "signal") {
        sys.source(file.path(target, "signal-strength", "run_arms.R"), envir = env)
        env$prepare_signal_panel(stage, seed, config$profile)
      } else {
        sys.source(file.path(target, "paired-panel", "scripts", "generate_grid.R"), envir = env)
        env$save_grid_inputs(stage, seed)
      }
      "complete"
    }, error = function(e) {
      if (!conditionMessage(e) %in% c("Unstable GLS simulation DGP; reduce the signal or baseline.",
          "Unstable grid DGP.", "No source available for the requested rewiring.")) stop(e)
      "unstable"
    })
    history[[attempt]] <- list(seed = seed, status = result)
    meta <- list(identity = identity, seed = seed, status = result, history = history)
    if (result == "complete") {
      files <- list.files(stage, recursive = TRUE)
      meta$hashes <- s2_hash(setNames(file.path(stage, files), files))
      destination <- file.path(job, "results")
      if (dir.exists(destination) || !file.rename(stage, destination)) stop("Could not publish ", destination)
    } else unlink(stage, recursive = TRUE)
    s2_save(meta, path)
    if (result == "complete" || config$unstable == "record") return(meta)
  }
}
s2_panels <- function(config, folder, study, seed) {
  if (study == "paired") return(setNames(lapply(s2_cases(study), function(id)
    readRDS(file.path(folder, "inputs", paste0(id, ".rds")))), s2_cases(study)))
  env <- new.env(parent = globalenv())
  sys.source(file.path(dirname(config$here), "directed-grid", "signal-strength", "run_arms.R"), envir = env)
  saved <- env$read_signal_panel(folder, seed, config$profile)
  setNames(lapply(saved$views, function(view) {
    z <- view$simulation
    # The simulator stores the initial observed lag on its transformed scale.
    pre_history <- matrix(round(expm1(z$X_raw[1L, ] * z$scale + z$center)), nrow = 1L)
    list(Y = z$Y, pre_history = pre_history, X_raw = z$X_raw, truth_lambda = z$lambda, split = view$split,
         covariates = view$covariates, graph = saved$design$graph, signal = z$signal)
  }), s2_cases(study, config$profile))
}
