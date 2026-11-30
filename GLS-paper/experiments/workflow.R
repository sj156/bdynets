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
source(file.path(dirname(workflow_file), "01-graph-error", "design.R"), local = TRUE)
