# Keep the source IDs of saved fits stable when moving scheduling outside
# the fitting code. The stored names refer to the same scientific sources.
workflow_file <- tail(Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile)), 1L)[[1L]]
source(file.path(dirname(workflow_file), "fit-workflow.R"), local = TRUE)
file_digests <- experiment_source_digest
experiment_source_digest <- function(source_dir, files) {
  paths <- files
  paths[files == "workflow.R"] <- "fit-workflow.R"
  paths[files == "study.R"] <- "study-worker.R"
  setNames(file_digests(source_dir, paths), files)
}
source(file.path(dirname(workflow_file), "study1-benchmarks.R"), local = TRUE)
study1_dir <- file.path(dirname(workflow_file), "01-graph-error")
# Keep the original adapter's file hashes for previously fitted non-neural
# methods. Only the two neural forecasts and their job identities change.
source(file.path(study1_dir, "neural-models.R"), local = TRUE)
source(file.path(study1_dir, "neural-training.R"), local = TRUE)
source(file.path(study1_dir, "neural-runtime.R"), local = TRUE)
environment(study1_fit_runner)$experiment_job_identity <- study1_native_neural_identity
source(file.path(dirname(workflow_file), "01-graph-error", "design.R"), local = TRUE)
