# Study 3 keeps its scientific fits and uses the same native neural code as Study 1.
surge_fit_runner <- local({
  worker <- core_experiment_runner
  core <- environment(worker)
  experiment_job_identity <- function(source_dir, spec, runtime, fit_sources) {
    original <- core$experiment_job_identity(source_dir, spec, runtime, fit_sources)
    native <- study1_native_neural_identity(source_dir, spec, runtime,
      c(fit_sources, "study3-benchmarks.R"))
    function(method, ...) {
      if (method == "graph-wavenet") native(method, ...) else original(method, ...)
    }
  }
  fit_experiment_method <- function(method, panel, profile, seed, dir, ...) {
    if (method == "graph-wavenet") {
      prediction <- study1_neural_forecast(method, panel, profile, seed, dir)
      return(setNames(list(forecast_metrics(panel, prediction)), method))
    }
    core$fit_experiment_method(method, panel, profile, seed, dir, ...)
  }
  save_atomic <- environment(study1_fit_runner)$save_atomic
  environment(worker) <- environment()
  worker
})
before_surge_runner <- run_experiment
run_experiment <- function(case, action, ...) {
  if (case == "03-surges" && action == "fit") return(surge_fit_runner(case, action, ...))
  before_surge_runner(case, action, ...)
}
