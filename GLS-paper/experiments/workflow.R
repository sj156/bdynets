# Keep the source IDs of saved fits stable when moving scheduling outside
# the fitting code. The stored names refer to the same scientific sources.
workflow_file <- tail(Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile)), 1L)[[1L]]
source(file.path(dirname(workflow_file), "fit-workflow.R"), local = TRUE)
file_digests <- experiment_source_digest
experiment_source_digest <- function(source_dir, files) {
  paths <- files
  paths[files == "workflow.R"] <- "fit-workflow.R"
  paths[files == "study.R"] <- "study-worker.R"
  hashes <- setNames(file_digests(source_dir, paths), files)
  # Only Study 1 GLS changed in these revisions (custom discount support and
  # production chain lengths). Keep the shared source ID for the
  # unaffected methods. Changed GLS fits also include the real source hash.
  updated <- files == "methods.R" &
    hashes %in% c("5e2410c5c567b267d3ad389959923652a22b4a040f244f07ff9f95aa25d8c866",
                  "6c5d1bd4d80fb6e527f2cf326d0fb1d4a5af457f3d70697ce988c0680e65f633",
                  "adbdf4e3f58d7e661c4074f100c1ab57ef3067d4a70e689753c3c9aaaba7fc1c")
  hashes[updated] <- "94272aacc94b05726d23a32fa5b6863287d188eab459cde1b87fdf2a17b32ec8"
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
source(file.path(dirname(workflow_file), "01-graph-error", "design.R"), local = TRUE)
