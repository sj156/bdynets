# Both groups regenerate the same frozen inputs, including the redraw sequence.
s2_seed <- function(study, rep, attempt = 1L)
  as.integer(c(signal = 20261011, paired = 20261130)[[study]] + (rep - 1 + 50 * (attempt - 1)) * 100003)
s2_data <- function(config, rep, study) {
  job <- s2_folder(config$data_root, rep, study)
  path <- file.path(job, if(s2_flat(config)) "generation.rds" else "data.rds")
  # A completed adaptive input is an immutable archive with a committed manifest.
  # The hash check below is read-only, including on an external data volume.
  committed <- (isTRUE(config$adaptive) || isTRUE(config$family)) && file.exists(path) && identical(readRDS(path)$status,"complete")
  if (!committed) {
    lock <- s2_lock(file.path(job, "data.lock"), wait = TRUE)
    on.exit(filelock::unlock(lock))
  }
  identity <- list(split_design = "rolling-half", study = study, replicate = rep, profile = config$profile,
                   runtime = config$runtime, policy = config$unstable)
  history <- list()
  if (file.exists(path)) {
    meta <- readRDS(path)
    # Completed panels can be reused with the new sampler. Verify the sampling
    # design, deterministic redraw seed and every archived input byte below.
    check <- names(identity)
    if ((isTRUE(config$adaptive) || isTRUE(config$family)) && identical(meta$status, "complete")) {
      check <- setdiff(check, "runtime")
      if (!length(meta$history) || !length(meta$hashes) ||
          !identical(meta$seed, s2_seed(study, rep, length(meta$history))))
        stop("Invalid frozen panel manifest: ", job)
    }
    if (!identical(meta$identity[check], identity[check])) stop("Frozen data settings differ: ", job)
    history <- meta$history
    if (meta$status == "complete") {
      base <- if (s2_flat(config)) config$study_root else file.path(job,"results")
      if (!identical(meta$hashes, s2_hash(setNames(file.path(base,names(meta$hashes)), names(meta$hashes)))))
        stop("Frozen inputs changed: ", job)
      return(meta)
    }
    if (config$unstable == "record") return(meta)
  }
  repeat {
    attempt <- length(history) + 1L; seed <- s2_seed(study, rep, attempt)
    if (is.na(seed) || seed > 2100000000) stop("Reserved generation seeds exhausted.")
    stage <- tempfile("inputs-", tmpdir = if(s2_flat(config)) tempdir() else job); dir.create(stage)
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
    if (result == "complete" && s2_flat(config)) {
      meta$hashes <- s2_publish_data(config,rep,study,job,stage,seed)
      unlink(stage,recursive=TRUE)
    } else if (result == "complete") {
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

# The generation lock covers all conditions in this paired batch. Replaying a
# partially published batch verifies each existing file before writing the rest.
s2_publish_data <- function(config,rep,study,job,stage,seed) {
  ids <- s2_cases(study,config$profile)
  paths <- vapply(ids,function(id) s2_input(config,rep,stage,id),character(1))
  publish <- function(value,path) {
    if (file.exists(path)) {
      if (!identical(readRDS(path),value)) stop("Partial generation differs: ",path)
    } else s2_save(value,path)
  }
  if (study == "signal") {
    env <- new.env(parent=globalenv())
    sys.source(file.path(dirname(config$here),"directed-grid","signal-strength","run_arms.R"),env)
    saved <- env$read_signal_panel(stage,seed,config$profile)
    design <- file.path(job,"design.rds")
    publish(saved[setdiff(names(saved),"views")],design)
    for (i in seq_along(ids)) {
      view <- saved$views[[i]]
      stopifnot(identical(ids[i],sprintf("signal_%.2f",view$simulation$signal)))
      publish(c(view$simulation,view[c("split","covariates")]),paths[i])
    }
    paths <- c(paths,design)
  } else {
    for (id in ids) publish(readRDS(file.path(stage,"inputs",paste0(id,".rds"))),paths[id])
    tables <- list.files(stage,"[.]csv$",recursive=TRUE,full.names=TRUE)
    for (table in tables) {
      dest <- file.path(job,basename(table))
      if (file.exists(dest)) {
        if (unname(tools::md5sum(dest)) != unname(tools::md5sum(table))) stop("Partial generation differs: ",dest)
      } else bdynets::bdynets_atomic_write(dest,function(tmp) stopifnot(file.copy(table,tmp,overwrite=TRUE)))
      paths <- c(paths,dest)
    }
  }
  s2_hash(setNames(paths,substring(paths,nchar(config$study_root)+2L)))
}
