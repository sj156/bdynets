# Public entry points select a fixed group; no --arm option or Python launcher.
s2_main <- function(group, entry, args) {
  here <- file.path(dirname(dirname(entry)), "experiments", "study2")
  env <- environment(s2_main)
  for (name in c("metrics.R", "cli.R", "io.R", "data.R", "schedule.R", "report.R", "signal-fit.R", paste0(group, ".R")))
    if (file.exists(file.path(here, name))) sys.source(file.path(here, name), envir = env)
  task_arg <- args[startsWith(args, "--task=")]
  if (length(task_arg)) {
    if (length(args) != 1L) stop("Internal worker takes one task file.")
    task <- readRDS(sub("^--task=", "", task_arg))
    if (task$config$group != group || task$config$entry != entry) stop("Worker entry mismatch.")
    .libPaths(task$config$libraries)
    return(s2_worker(task$config, task$replicate, task$study))
  }
  config <- s2_options(group, entry, args)
  if (group == "report") config$action <- "report"
  if (config$action == "report") return(s2_report(config))
  tasks <- s2_tasks(config); cap <- s2_capacity(config, nrow(tasks))
  s2_plan(config, tasks, cap)
  if (config$action == "plan") return(invisible(NULL))
  deps <- c("bdynets", "digest", "filelock", "processx")
  missing <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Run GLS-paper/setup_environment.R. Missing: ", paste(missing, collapse = ", "))
  if (group == "competitors" && config$action == "run") {
    selected <- unique(unlist(lapply(config$studies, function(s) s2_selected(config, s))))
    if ("lasso" %in% selected && !requireNamespace("glmnet", quietly = TRUE))
      stop("Run GLS-paper/setup_environment.R --directed-grid.")
    if (any(c("stgcn", "graph-wavenet") %in% selected)) s2_competitor_code(config)$study1_torch_runtime()
  }
  config$runtime <- s2_runtime(here); config$libraries <- .libPaths()
  # Propagate dynamically selected libraries to any scientific Rscript children.
  Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  s2_schedule(config, tasks, cap)
}
