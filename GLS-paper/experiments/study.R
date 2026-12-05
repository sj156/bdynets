study_file <- tail(Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile)), 1L)[[1L]]
source(file.path(dirname(study_file), "study-worker.R"), local = TRUE)
source(file.path(dirname(study_file), "..", "setup-experiment.r"), local = TRUE)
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
study_scheduler <- study_arm_cli
study_arm_cli <- function(study, arm, entry, args) {
  if (!study %in% c(1L,3L)) return(study_scheduler(study, arm, entry, args))
  study_entry(study, args, function(opts) study_scheduler(study, arm, entry, opts))
}
