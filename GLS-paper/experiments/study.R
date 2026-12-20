study_file <- tail(Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile)), 1L)[[1L]]
source(file.path(dirname(study_file), "study-worker.R"), local = TRUE)
source(file.path(dirname(study_file), "01-graph-error", "defaults.R"), local = TRUE)
serial_study_cli <- study_arm_cli

study_arm_cli <- function(study, arm, entry, args) {
  if (study == 1L) {
    supplied <- sub("=.*$", "", sub("^--", "", args))
    missing <- setdiff(names(study1_defaults), supplied)
    for (key in missing)
      args <- c(args, paste0("--", key, "=", study1_defaults[[key]]))
  }
  action <- sub("^--action=", "", args[startsWith(args, "--action=")])
  if (!length(action)) action <- "plan"
  if (any(grepl("^--discount-(grid|range)(=|$)", args)) &&
      !(study == 1L && arm == "gls" && length(action) == 1L && action %in% c("run", "plan")))
    stop("Discount options apply to Study 1 GLS --action=run or --action=plan.", call. = FALSE)
  scheduled <- c("plan", "run", if (study %in% 2:3) "data")
  if (!study %in% 1:3 || length(action) != 1L || !action %in% scheduled)
    return(serial_study_cli(study, arm, entry, args))
  shared <- file.path(dirname(dirname(entry)), "experiments")
  for (name in c("designs.R", "methods.R", "external.R", "workflow.R", "panel-schedule.R"))
    source(file.path(shared, name), local = environment(study_arm_cli))
  queue <- Sys.getenv(sprintf("BDYNETS_STUDY%d_QUEUE", study))
  if (action != "plan" && nzchar(queue)) {
    run_panel_worker(queue, shared, study, arm, entry)
  } else {
    schedule_panels(shared, study, arm, entry, action, args)
  }
}

source(file.path(dirname(study_file), "results-layout.R"), local = TRUE)
source(file.path(dirname(study_file), "adaptive-panel-study.R"), local = TRUE)
source(file.path(dirname(study_file), "gls-panel-family.R"), local = TRUE)
study_scheduler <- study_arm_cli
study_arm_cli <- function(study, arm, entry, args) {
  if (!study %in% c(1L,3L)) return(study_scheduler(study, arm, entry, args))
  model_flag <- startsWith(args, "--model=")
  if (sum(model_flag) > 1L || (any(model_flag) && arm != "gls"))
    stop("Supply --model once to a GLS launcher.", call. = FALSE)
  queued <- nzchar(Sys.getenv(sprintf("BDYNETS_STUDY%d_QUEUE", study)))
  reporting <- identical(panel_family_flag(args, "action", "plan"), "report")
  default <- if ((arm == "gls" || reporting) && !queued) "both" else "vanilla"
  model <- if (any(model_flag)) sub("^--model=", "", args[model_flag]) else default
  if (!model %in% c("both", "vanilla", "adaptive")) stop("Choose --model=both, vanilla or adaptive.", call. = FALSE)
  opts <- args[!model_flag]
  if (study == 3L && arm == "gls") {
    shared <- file.path(dirname(dirname(entry)),"experiments")
    source(file.path(shared,"03-surges","comparison-archive.R"), local=TRUE)
    archive <- if (!queued) surge_comparison_archive(opts)
    published <- if (queued) identical(Sys.getenv("BDYNETS_STUDY3_PILOT_SCHEDULE"),"published") else identical(archive$profile,"pilot")
    old_options <- options(bdynets.study3.published_pilot=published)
    on.exit(options(old_options),add=TRUE)
    if (!is.null(archive)) {
      action <- panel_family_flag(opts,"action","plan")
      opts <- archive$args
      if (archive$profile=="pilot") surge_published_scores(entry)
      if (!action %in% c("data","plan","run","report")) stop("Choose plan, data, run or report.")
      if (action=="data") {
        message("Verified frozen Study 3 ",archive$profile," inputs; existing panels are ready.")
        return(invisible(NULL))
      }
      if (!any(model_flag) && (arm=="gls" || reporting)) {
        model <- "adaptive"
        message(if (archive$profile=="pilot") "Reusing the published pilot vanilla scores. Scheduling adaptive additions."
                else "Full simulation archive: adaptive additions only; the published pilot is a different cohort.")
        if (reporting) return(surge_archive_report(archive,entry))
      }
      if (archive$profile=="pilot") {
        old <- Sys.getenv("BDYNETS_STUDY3_PILOT_SCHEDULE",unset=NA_character_)
        on.exit(if(is.na(old)) Sys.unsetenv("BDYNETS_STUDY3_PILOT_SCHEDULE") else Sys.setenv(BDYNETS_STUDY3_PILOT_SCHEDULE=old),add=TRUE)
        Sys.setenv(BDYNETS_STUDY3_PILOT_SCHEDULE="published")
      }
    }
  }
  opts <- panel_family_archive_args(study, opts)
  study_entry(study, opts, function(opts) {
    if (model == "both") run_panel_family(study, entry, opts)
    else if (model == "adaptive") adaptive_study_entry(study, entry, opts)
    else study_scheduler(study, arm, entry, opts)
  })
}
