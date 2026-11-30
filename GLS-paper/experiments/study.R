study_file <- tail(Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile)), 1L)[[1L]]
source(file.path(dirname(study_file), "study-worker.R"), local = TRUE)
serial_study_cli <- study_arm_cli

study_arm_cli <- function(study, arm, entry, args) {
  action <- sub("^--action=", "", args[startsWith(args, "--action=")])
  if (!length(action)) action <- "plan"
  if (any(grepl("^--discount-(grid|range)(=|$)", args)) &&
      !(study == 1L && arm == "gls" && length(action) == 1L && action %in% c("run", "plan")))
    stop("Discount options apply to Study 1 GLS --action=run or --action=plan.", call. = FALSE)
  if (study != 1L || length(action) != 1L || !action %in% c("run", "plan"))
    return(serial_study_cli(study, arm, entry, args))
  shared <- file.path(dirname(dirname(entry)), "experiments")
  for (name in c("designs.R", "methods.R", "external.R", "workflow.R", "panel-schedule.R"))
    source(file.path(shared, name), local = environment(study_arm_cli))
  queue <- Sys.getenv("BDYNETS_STUDY1_QUEUE")
  if (action == "run" && nzchar(queue)) {
    run_panel_worker(queue, shared, study, arm, entry)
  } else {
    schedule_panels(shared, study, arm, entry, action, args)
  }
}
