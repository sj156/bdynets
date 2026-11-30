# The model code and settings for the two neural comparators are shared with
# the directed-grid benchmark. Only the supplied graph and counts are exported.
.study1_neural_driver <- local({
  paths <- Filter(function(path) length(path) == 1L && basename(path) == "study1-benchmarks.R",
                  lapply(sys.frames(), function(frame) frame$ofile))
  file.path(dirname(normalizePath(tail(paths, 1L)[[1L]])), "study1_neural.py")
})

source(file.path(dirname(.study1_neural_driver), "01-graph-error", "neighbor-recovery.R"), local = TRUE)

study1_neural_forecast <- function(method, panel, profile, seed, dir) {
  s <- panel$split
  rows <- unlist(s[c("train", "validation", "test")], use.names = FALSE)
  if (!identical(as.integer(rows), seq_len(nrow(panel$Y))))
    stop("Study 1 requires chronological training, validation and test blocks.")
  python <- Sys.getenv("BDYNETS_PYTHON", unset = "python3")
  if (!nzchar(Sys.which(python))) stop("Set BDYNETS_PYTHON to a Python with NumPy, pandas and PyTorch.")
  input <- tempfile("study1-neural-input-")
  dir.create(input)
  on.exit(unlink(input, recursive = TRUE), add = TRUE)
  write_input <- function(x, name)
    utils::write.table(x, file.path(input, name), sep = ",", row.names = FALSE, col.names = FALSE)
  write_input(panel$Y, "Y.csv")
  write_input(panel$graph$A, "A.csv")
  if (ncol(panel$covariates)) write_input(panel$covariates, "Q.csv")
  args <- c(.study1_neural_driver, "--method", method, "--input", input,
            "--output", normalizePath(dir), "--profile", profile, "--seed", seed,
            "--train", length(s$train), "--validation", length(s$validation))
  logfile <- file.path(dir, paste0(method, ".log"))
  status <- system2(python, vapply(args, shQuote, character(1)), stdout = logfile, stderr = logfile)
  if (status != 0L)
    stop(method, " failed: ", paste(tail(readLines(logfile, warn = FALSE), 6L), collapse = "\n"))
  forecast <- as.matrix(utils::read.csv(file.path(dir, paste0(method, "-mean.csv")), header = FALSE))
  if (!identical(dim(forecast), c(length(s$test), ncol(panel$Y))) || any(!is.finite(forecast) | forecast <= 0))
    stop("Invalid one-step count forecasts from ", method)
  list(mean = unname(forecast))
}

fit_study1_benchmark <- function(method, panel, profile, seed, dir) {
  if (method == "sa-pgss")
    return(fit_experiment_method(method, panel, profile, seed, dir, cores = 1L,
      checkpoint_every = NULL, chunk_size = NULL, resume = FALSE, fit_id = NULL, case = "01-graph-error"))
  if (method %in% c("pnar1", "pnar2")) {
    fc <- bdynets::gls_pnar_forecast(panel$Y, panel$graph, panel$covariates,
      panel$split$train, panel$split$test, order = if (method == "pnar1") 1L else 2L,
      pooled = FALSE, standardize = TRUE, pre_history = panel$pre_history)
  } else if (method %in% c("stgcn", "graph-wavenet")) {
    fc <- study1_neural_forecast(method, panel, profile, seed, dir)
  } else stop("Unknown Study 1 competitor: ", method)
  setNames(list(forecast_metrics(panel, fc)), method)
}


study1_new_benchmarks <- c("pnar1", "pnar2", "poisson-lasso", "sa-pgss", "stgcn", "graph-wavenet")
# Method positions determine seeds, so append the new fits after the original four.
experiment_catalog[["01-graph-error"]]$methods <- c(
  experiment_catalog[["01-graph-error"]]$methods, study1_new_benchmarks)
experiment_catalog[["01-graph-error"]]$arms$competitors <- c("pooled-pnar", study1_new_benchmarks)

study1_python_runtime <- function() {
  python <- graph_wavenet_runtime()
  if (!isTRUE(python$available)) stop("Study 1 needs a BDYNETS_PYTHON with NumPy, pandas and PyTorch.")
  exe <- Sys.getenv("BDYNETS_PYTHON", unset = "python3")
  version <- suppressWarnings(system2(exe, c("-c", shQuote("import pandas; print(pandas.__version__)")),
                                      stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(version, "status"))) stop("Study 1 needs pandas in BDYNETS_PYTHON.")
  python$versions$pandas <- tail(version, 1L)
  python
}

study1_method_identity <- function(source_dir, spec, runtime, fit_sources) {
  original <- experiment_job_identity(source_dir, spec, runtime, fit_sources)
  common <- experiment_source_digest(source_dir, c("methods.R", "workflow.R", fit_sources))
  runtime_id <- digest::digest(runtime, algo = "sha256")
  cache <- new.env(parent = emptyenv())
  function(method, profile, method_seed, controls, output) {
    gls <- method %in% c("gls", "gls-restricted", "gls-flat")
    if (!gls && !method %in% study1_new_benchmarks) return(original(method, profile, method_seed, controls, output))
    if (is.null(cache[[method]])) {
      neural <- method %in% c("stgcn", "graph-wavenet")
      files <- c("study1-benchmarks.R", if (gls || method == "poisson-lasso") "01-graph-error/neighbor-recovery.R",
                 if (method == "sa-pgss") "external.R",
                 if (neural) c("study1_neural.py", "directed-grid/benchmarks/run_deep_benchmarks.py"),
                 if (method == "graph-wavenet") "directed-grid/benchmarks/external/Graph-WaveNet/model.py")
      cache[[method]] <- list(files = experiment_source_digest(source_dir, files),
                             python = if (neural) study1_python_runtime())
    }
    key <- list(method = method, profile = profile, seed = method_seed, runtime = runtime_id,
                code = common, external = cache[[method]], controls = controls, upstream = NULL)
    list(id = digest::digest(key, algo = "sha256"), details = key)
  }
}

# Reuse the historical panel locks, checkpoints, scoring and collection. Give the
# graph-error fitter its own method dispatch and job writer. The original scientific
# sources and job identities remain verifiable for all previously available fits.
core_experiment_runner <- run_experiment
study1_fit_runner <- local({
  worker <- core_experiment_runner
  core <- environment(worker)
  experiment_job_identity <- study1_method_identity
  fit_experiment_method <- function(method, panel, profile, seed, dir, cores,
                                    checkpoint_every, chunk_size, resume, fit_id, case) {
    if (method %in% c("gls", "gls-restricted", "gls-flat", "poisson-lasso"))
      return(study1_fit_neighbors(method, panel, profile, seed, dir, cores, checkpoint_every,
                                  chunk_size, resume, fit_id, case))
    if (method %in% study1_new_benchmarks)
      return(fit_study1_benchmark(method, panel, profile, seed, dir))
    core$fit_experiment_method(method, panel, profile, seed, dir, cores,
                               checkpoint_every, chunk_size, resume, fit_id, case)
  }
  save_atomic <- function(x, path) {
    if (basename(path) == "job.rds" && x$method %in% study1_new_benchmarks &&
        identical(x$status, "complete")) {
      files <- switch(x$method, "poisson-lasso" = "validation.csv", "sa-pgss" = "sa-pgss-tuning.rds",
                      "stgcn" =, "graph-wavenet" = paste0(x$method, c("-mean.csv", ".json", "-weights.pt")),
                      character())
      x$artifact_hashes <- experiment_source_digest(dirname(path), files)
      if (anyNA(x$artifact_hashes)) stop("Missing saved Study 1 method artifact: ", dirname(path))
      x$record_id <- NULL
      x$record_id <- digest::digest(x, algo = "sha256")
    }
    core$save_atomic(x, path)
  }
  environment(worker) <- environment()
  worker
})

run_experiment <- function(case, action, ...) {
  if (case == "01-graph-error" && action == "fit") study1_fit_runner(case, action, ...)
  else core_experiment_runner(case, action, ...)
}
