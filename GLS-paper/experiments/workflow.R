# Keep the source IDs of saved fits stable when moving scheduling outside
# the fitting code. The stored names refer to the same scientific sources.
workflow_file <- tail(Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile)), 1L)[[1L]]
source(file.path(dirname(workflow_file), "results-layout.R"), local = TRUE)
source(file.path(dirname(workflow_file), "fit-workflow.R"), local = TRUE)
file_digests <- experiment_source_digest
experiment_source_digest <- function(source_dir, files) {
  paths <- files
  paths[files == "workflow.R"] <- "fit-workflow.R"
  paths[files == "study.R"] <- "study-worker.R"
  hashes <- setNames(file_digests(source_dir, paths), files)
  # The independent-baseline branch of methods.R is unchanged. Preserve its
  # archived identity for vanilla jobs, including the Study 1 ./methods.R key.
  if (!identical(getOption("bdynets.study.baseline_pooling"), "adaptive")) {
    same <- paths %in% c("methods.R", "./methods.R") &
      hashes == "5b54f0234a258f3bd739914bbeb83d425ad76bdd860d62d148060253022f33eb"
    hashes[same] <- "3585c8469406159aaaab531192cd07fe20e10e3000deee8da831144eb02644cc"
  }
  hashes <- layout_legacy_ids(hashes, dirname(workflow_file))
  # Only Study 1 GLS changed in these revisions. Keep the shared source ID for the
  # unaffected methods. Changed GLS fits also include the real source hash.
  updated <- files == "methods.R" &
    hashes %in% c("5e2410c5c567b267d3ad389959923652a22b4a040f244f07ff9f95aa25d8c866",
                  "6c5d1bd4d80fb6e527f2cf326d0fb1d4a5af457f3d70697ce988c0680e65f633",
                  "adbdf4e3f58d7e661c4074f100c1ab57ef3067d4a70e689753c3c9aaaba7fc1c",
                  "ad93f69a2a9ab78d7ba90160262e8e61e24b0a45b0e82612fd704047c2e90c29",
                  "d244bfd8e3d703621407370f1e4f76781dc7a264fc8ac372b2808ddfb291dd92")
  hashes[updated] <- "94272aacc94b05726d23a32fa5b6863287d188eab459cde1b87fdf2a17b32ec8"
  # Optional conditions add selection and provenance checks. A baseline fit
  # uses exactly its original inputs, method cache ID and worker settings.
  old_workflow <- c(workflow.R = "47f480357546126ccd3675b2fe4615886caea08babbe1e4c244838d1bc93e8bc",
                    study.R = "cfbfbb1bdd69c10e03c5105e721ac739ef2359e9b4384e84e432cc9efbf0c548")
  new_workflow <- c(workflow.R = "edfa2317ac3cad3c821ef7804c0d98ee18fac47a8a3acbf71ca525d02488c4ac",
                    study.R = "7a8ea47e9a459785dfcac4f5bb7a2841561d35f8a93373155810be2b0bd06178")
  for (name in names(new_workflow)) {
    matches <- files == name & hashes %in% new_workflow[[name]]
    hashes[matches] <- old_workflow[[name]]
  }
  hashes
}
source(file.path(dirname(workflow_file), "study1-benchmarks.R"), local = TRUE)
study1_dir <- file.path(dirname(workflow_file), "01-graph-error")
# Keep the original adapter's file hashes for previously fitted non-neural
# methods. Only the two neural forecasts and their job identities change.
source(file.path(study1_dir, "neural-models.R"), local = TRUE)
source(file.path(study1_dir, "neural-training.R"), local = TRUE)
source(file.path(study1_dir, "neural-runtime.R"), local = TRUE)
source(file.path(study1_dir, "discount-options.R"), local = TRUE)
environment(study1_fit_runner)$experiment_job_identity <- study1_discount_identity
# Append the grid competitors after its four established methods. The method
# index determines the RNG seed and must stay stable for existing jobs.
grid <- experiment_catalog[["02-sparse-grid"]]
grid$arms$competitors <- experiment_catalog[["01-graph-error"]]$arms$competitors
grid_new_methods <- setdiff(grid$arms$competitors, grid$methods)
grid$methods <- c(grid$methods, grid_new_methods)
experiment_catalog[["02-sparse-grid"]] <- grid

grid_fit_runner <- local({
  worker <- core_experiment_runner
  core <- environment(worker)
  experiment_job_identity <- function(source_dir, spec, runtime, fit_sources) {
    original <- core$experiment_job_identity(source_dir, spec, runtime, fit_sources)
    benchmark <- study1_native_neural_identity(source_dir, spec, runtime, fit_sources)
    function(method, ...) {
      if (method %in% grid_new_methods) benchmark(method, ...) else original(method, ...)
    }
  }
  fit_experiment_method <- function(method, panel, profile, seed, dir, ...) {
    if (method %in% c("pnar1", "pnar2", "stgcn", "graph-wavenet"))
      return(fit_study1_benchmark(method, panel, profile, seed, dir))
    core$fit_experiment_method(method, panel, profile, seed, dir, ...)
  }
  save_atomic <- environment(study1_fit_runner)$save_atomic
  environment(worker) <- environment()
  worker
})
run_experiment <- function(case, action, ...) {
  if (action == "fit" && case == "02-sparse-grid") return(grid_fit_runner(case, action, ...))
  if (action == "fit" && case == "01-graph-error") return(study1_fit_runner(case, action, ...))
  core_experiment_runner(case, action, ...)
}
source(file.path(dirname(workflow_file), "01-graph-error", "design.R"), local = TRUE)
source(file.path(study1_dir, "strong-signal.R"), local = TRUE)
source(file.path(dirname(workflow_file), "study3-benchmarks.R"), local = TRUE)

# Only the marked original Study 3 pilot uses its published per-chain length.
# The terminal fit identity includes this schedule, and workers inherit it.
if (isTRUE(getOption("bdynets.study3.published_pilot"))) {
  experiment_chain_schedule <- local({
    regular <- experiment_chain_schedule
    function(case, profile) {
      schedule <- regular(case,profile)
      if (case=="03-surges" && profile=="pilot") {
        schedule$n_iter <- 5000L
        schedule$burn_mcmc <- 4000L
      }
      schedule
    }
  })
}
