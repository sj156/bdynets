# Study 3 keeps its scientific fits and uses the same native neural code as Study 1.
# Keep the shared Study 1 sources and fit identities unchanged.
experiment_chain_schedule <- local({
  original <- experiment_chain_schedule
  function(case, profile) {
    schedule <- original(case, profile)
    if (case == "03-surges" && profile != "smoke") {
      schedule$n_iter <- 15000L
      schedule$burn_mcmc <- 5000L
    }
    schedule
  }
})

surge_fit_runner <- local({
  worker <- core_experiment_runner
  core <- environment(worker)
  experiment_job_identity <- function(source_dir, spec, runtime, fit_sources) {
    original <- core$experiment_job_identity(source_dir, spec, runtime, fit_sources)
    native <- study1_native_neural_identity(source_dir, spec, runtime,
      c(fit_sources, "study3-benchmarks.R"))
    function(method, profile, ...) {
      if (method == "graph-wavenet") return(native(method, profile, ...))
      identity <- original(method, profile, ...)
      if (method %in% c("gls", "gls-own") && profile != "smoke") {
        identity$details$chain_schedule <- experiment_chain_schedule("03-surges", profile)
        identity$id <- digest::digest(identity$details, algo = "sha256")
      }
      identity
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
