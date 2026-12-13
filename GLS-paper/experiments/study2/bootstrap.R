# Public entry points select a fixed group; no --arm option or Python launcher.
s2_main <- function(group, entry, args, family = FALSE) {
  here <- file.path(dirname(dirname(entry)), "experiments", "study2")
  env <- environment(s2_main)
  for (name in c("metrics.R", "cli.R", "io.R", "data.R", "schedule.R", "report.R", "family.R", "signal-fit.R", paste0(group, ".R")))
    if (file.exists(file.path(here, name))) sys.source(file.path(here, name), envir = env)
  task_arg <- args[startsWith(args, "--task=")]
  if (length(task_arg)) {
    if (length(args) != 1L) stop("Internal worker takes one task file.")
    task <- readRDS(sub("^--task=", "", task_arg))
    if (task$config$group != group || task$config$entry != entry) stop("Worker entry mismatch.")
    .libPaths(task$config$libraries)
    return(s2_worker(task$config, task$replicate, task$study))
  }
  # A results parent may contain a historical split-root run. Follow its frozen
  # datasets unless a modern-layout generation manifest already exists here.
  flat <- Sys.getenv("BDYNETS_FLAT_STUDY_ROOT")
  parent <- dirname(flat)
  if (nzchar(flat) && !dir.exists(file.path(flat,"workers","generation")) &&
      dir.exists(file.path(parent,"study2-data","rolling-half"))) {
    Sys.unsetenv("BDYNETS_FLAT_STUDY_ROOT")
    on.exit(Sys.setenv(BDYNETS_FLAT_STUDY_ROOT=flat),add=TRUE)
    args <- c(args[!startsWith(args,"--output=")],paste0("--data-root=",file.path(parent,"study2-data")),
      paste0("--output=",file.path(parent,paste0("study2-",group))),
      paste0("--gls-root=",file.path(parent,"study2-gls")),
      paste0("--competitors-root=",file.path(parent,"study2-competitors")))
  }
  models <- args[startsWith(args,"--model=")]
  if (group %in% c("gls","report") && (!length(models) || identical(models,"--model=both"))) {
    args <- args[!startsWith(args,"--model=")]
    vanilla <- s2_options(group,entry,c(args,"--model=vanilla"))
    if (group == "report" || vanilla$action == "report") {
      s2_family_report(vanilla,s2_options(group,entry,c(args,"--model=adaptive")))
      competitors <- unlist(lapply(vanilla$reps,function(r) vapply(vanilla$studies,function(s)
        file.path(s2_folder(vanilla$competitors_root,r,s),"worker.rds"),character(1))))
      if (all(file.exists(competitors)) && all(vapply(competitors,function(p)
            identical(readRDS(p)$status,"complete"),logical(1)))) s2_report(vanilla)
      return(invisible(NULL))
    }
    s2_main(group,entry,c(args,"--model=vanilla"),family=TRUE)
    if (vanilla$action != "data") s2_main(group,entry,c(args,"--model=adaptive"),family=TRUE)
    return(invisible(NULL))
  }
  config <- s2_options(group, entry, args)
  config$family <- family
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
  if (family && group == "gls" && !config$adaptive && config$action == "run") {
    # A complete historical worker is immutable. Verify panel identity and the
    # published fit and score files before excluding it from today's queue.
    complete <- vapply(seq_len(nrow(tasks)),function(i) {
      r <- tasks$replicate[i]; study <- tasks$study[i]
      folder <- s2_folder(config$gls_root,r,study)
      record <- file.path(folder,"worker.rds")
      if (!file.exists(record) || !identical(readRDS(record)$status,"complete")) return(FALSE)
      s2_family_scores(config,r,study,s2_data(config,r,study))
      TRUE
    },logical(1))
    if(any(complete)) message("Verified archived vanilla workers: ",sum(complete))
    tasks <- tasks[!complete,,drop=FALSE]
    if(!nrow(tasks)) return(invisible(NULL))
    cap <- s2_capacity(config,nrow(tasks))
  }
  s2_schedule(config, tasks, cap)
}
