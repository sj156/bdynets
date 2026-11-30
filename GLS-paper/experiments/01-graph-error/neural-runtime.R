# Identify the native benchmarks separately from the archived Python fits.
# A fresh non-neural fit or a report can run with no torch installation.
study1_torch_runtime <- function() {
  if (!requireNamespace("torch", quietly = TRUE) || !torch::torch_is_installed())
    stop("The Study 1 neural forecasts need R torch and LibTorch. See GLS-paper/study1-README.md.")
  root <- torch::torch_install_path()
  libraries <- list.files(file.path(root, c("lib", "bin")),
    pattern = "^(lib)?(torch_cpu|lantern)[.](so|dll|dylib)$", full.names = TRUE)
  if (!length(libraries)) stop("Cannot identify the native torch libraries under ", root)
  list(implementation = "R torch", version = as.character(utils::packageVersion("torch")),
       device = "cpu", libraries = setNames(vapply(libraries, function(path)
         digest::digest(file = path, algo = "sha256"), character(1), USE.NAMES = FALSE), basename(libraries)))
}

study1_native_neural_identity <- function(source_dir, spec, runtime, fit_sources) {
  legacy <- study1_method_identity(source_dir, spec, runtime, fit_sources)
  common <- experiment_source_digest(source_dir, c("methods.R", "workflow.R", fit_sources))
  runtime_id <- digest::digest(runtime, algo = "sha256")
  native <- NULL
  function(method, profile, method_seed, controls, output) {
    if (!method %in% c("stgcn", "graph-wavenet"))
      return(legacy(method, profile, method_seed, controls, output))
    if (is.null(native)) {
      files <- c("study1-benchmarks.R", file.path("01-graph-error",
        c("neural-runtime.R", "neural-models.R", "neural-training.R")))
      hashes <- experiment_source_digest(source_dir, files)
      if (anyNA(hashes)) stop("Missing Study 1 neural benchmark source")
      native <<- list(files = hashes, torch = study1_torch_runtime())
    }
    key <- list(method = method, profile = profile, seed = method_seed, runtime = runtime_id,
                code = common, external = native, controls = controls, upstream = NULL)
    list(id = digest::digest(key, algo = "sha256"), details = key)
  }
}
