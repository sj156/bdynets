# The family dispatch is outside the identity of the individual fit workers.
# A worker still receives exactly one prior, method list and frozen dataset.
panel_family_flag <- function(args, key, default) {
  prefix <- paste0("--", key, "=")
  value <- args[startsWith(args, prefix)]
  if (length(value) > 1L) stop("Repeated --", key)
  if (length(value)) substring(value, nchar(prefix) + 1L) else default
}

panel_family_archive_args <- function(study, args) {
  # The first published Study 1 SSD has a separate panel tree. A results-parent
  # command should find it before creating another copy in the flat layout.
  parent <- panel_family_flag(args, "results-dir", NULL)
  if (is.null(parent)) return(args)
  expanded <- path.expand(parent)
  common <- file.path(expanded, study_names[study], "config.rds")
  old <- file.path(expanded, paste0("study",study))
  data <- file.path(old, "panels")
  if (file.exists(common) || !file.exists(file.path(data, study_cases[study], "panels.csv"))) return(args)
  if (any(grepl("^--(output|data-root)=", args))) stop("Choose a results parent or the original split roots.")
  c(args[!startsWith(args, "--results-dir=")], paste0("--output=",old), paste0("--data-root=",data))
}

panel_family_parent <- function(root, name) {
  if (flat_results()) file.path(dirname(root), name, basename(root)) else file.path(root, name)
}

verified_vanilla_jobs <- function(case, index, input, results, profile, seed, discount, helpers) {
  paths <- function(root) file.path(root, study_rep_path(case, index$scenario, index$replicate))
  folders <- file.path(paths(results), index$method)
  jobs <- file.path(folders, "job.rds")
  complete <- rep(FALSE, length(jobs))
  if (!any(file.exists(jobs))) return(complete)
  run <- readRDS(file.path(results, "config.rds"))
  frozen <- readRDS(file.path(input, "config.rds"))
  if (!identical(frozen$case,case) || !identical(frozen$profile,profile) || !identical(frozen$seed,seed))
    stop("Requested case, profile or seed differs from the shared dataset: ",input)
  if (!identical(run[c("case","profile","seed","generator_id")], frozen[c("case","profile","seed","generator_id")]) ||
      !identical(run$case, case) || !identical(run$profile, profile) || !identical(run$seed, seed) ||
      !is.null(run$runtime$baseline_pooling) ||
      (!identical(normalizePath(input), normalizePath(results)) && !identical(run$data_config_id, digest::digest(frozen, algo="sha256"))))
    stop("Vanilla run and requested frozen data differ: ", results)
  runtime <- digest::digest(run$runtime, algo = "sha256")
  expected <- helpers$experiment_chain_schedule(case, profile)
  inputs <- paths(input)
  catalog <- helpers$experiment_catalog[[case]]
  for (i in which(file.exists(jobs))) {
    job <- readRDS(jobs[i]); if (!identical(job$status, "complete")) next
    row <- index[i, ]; method <- row$method
    panel_seed <- helpers$experiment_panel_seed(case, profile, row$replicate, seed)
    files <- catalog$optional_sources[[row$scenario]]
    info <- helpers$check_panel_info(file.path(inputs[i], "panel-info.rds"), study_input(inputs[i], case, row$scenario),
      case, row$scenario, row$replicate, panel_seed, profile,
      if (length(files)) helpers$experiment_source_digest(helpers$source_dir, files))
    fit <- readRDS(file.path(folders[i], "fit.rds"))
    control <- fit$control
    rule <- bdynets:::.gls_launcher_selection()
    if (!identical(rule, control$selection)) stop("Incompatible selection rule in ", folders[i])
    selected <- if (rule == "dss") readRDS(file.path(folders[i], "dss.rds"))$d
    cached <- readRDS(file.path(folders[i], "scored-posterior.rds"))
    verified <- identical(job$record_id, digest::digest(job[setdiff(names(job),"record_id")], algo="sha256")) &&
      identical(job$fit_id, digest::digest(job$identity, algo="sha256")) && identical(job$identity$runtime, runtime) &&
      identical(job$case, case) && identical(job$scenario, row$scenario) && identical(job$replicate, row$replicate) &&
      identical(job$profile, profile) && identical(job$panel_md5, helpers$panel_identity(info)) && identical(job$method, method) &&
      identical(job$method_seed, panel_seed + match(method, catalog$methods)*311L) && identical(control$seed, job$method_seed) &&
      identical(unclass(control[names(expected)]), expected) && is.null(control$baseline_pooling) &&
      all(c(method,if (rule == "dss") paste0(method,"-dss")) %in% job$scores$method) &&
      identical(selected, cached$decisions$dss) &&
      (is.null(discount) || isTRUE(all.equal(control$discount_grid, discount, tolerance=1e-14)))
    if (!verified) stop("Saved vanilla fit differs from the requested panel, prior, MCMC schedule or scored record: ", folders[i])
    complete[i] <- TRUE
  }
  complete
}

run_panel_family <- function(study, entry, args) {
  action <- panel_family_flag(args, "action", "plan")
  if (action == "data") return(study_scheduler(study, "gls", entry, args))
  source_dir <- file.path(dirname(dirname(entry)), "experiments")
  for (f in c("designs.R", "methods.R", "external.R", "workflow.R")) source(file.path(source_dir, f), local = TRUE)
  case <- study_cases[study]
  original <- path.expand(panel_family_flag(args, "output", file.path(dirname(source_dir), "results")))
  data <- path.expand(panel_family_flag(args, "data-root", original))
  input <- study_case_root(data, case)
  results <- study_case_root(original, case)
  adaptive <- study_case_root(panel_family_parent(original, "adaptive"), case)
  if (action == "report") {
    # Keep the established HTML and competitor comparisons and add the paired family table.
    if (file.exists(file.path(adaptive, "config.rds"))) {
      adaptive_study_entry(study, entry, args)
    }
    old <- Sys.getenv("BDYNETS_GLS_FAMILY_REPORT", unset = NA_character_)
    on.exit(if (is.na(old)) Sys.unsetenv("BDYNETS_GLS_FAMILY_REPORT") else Sys.setenv(BDYNETS_GLS_FAMILY_REPORT=old))
    Sys.setenv(BDYNETS_GLS_FAMILY_REPORT=file.path(adaptive, "reports"))
    return(study_scheduler(study, "gls", entry, args))
  }
  if (!action %in% c("run", "plan")) stop("Choose plan, data, run or report.")
  profile <- match.arg(panel_family_flag(args,"profile","full"), c("smoke","pilot","full"))
  seed <- whole_number(panel_family_flag(args,"seed",if (study == 1L) study1_defaults$seed else "200425"), 50000000)
  spec <- experiment_catalog[[case]]
  rep_ids <- study_replicates
  environment(rep_ids) <- environment()
  reps <- rep_ids(panel_family_flag(args,"replicate",NULL),profile)
  scenarios <- study_scenarios(spec,panel_family_flag(args,"scenario","all"))
  methods <- choose_names(panel_family_flag(args,"method","all"),spec$arms$gls)
  index <- expand.grid(replicate=reps, scenario=scenarios, method=methods, stringsAsFactors=FALSE)
  discount <- if (study == 1L) study1_parse_discounts(args[grepl("^--discount-(grid|range)=", args)])
  checked <- verified_vanilla_jobs(case, index, input, results, profile, seed, discount, environment())
  message("Vanilla GLS: ",sum(checked)," verified fits, ",sum(!checked)," remaining.")
  if (action == "plan") {
    study_scheduler(study, "gls", entry, args)
  } else if (any(!checked)) {
    fit_args <- args
    # An archived package build may have produced part of the vanilla set.
    # Continue missing panels under the current runtime in a separate tree.
    config <- file.path(results,"config.rds")
    if (file.exists(config)) {
      runtime <- experiment_runtime()
      saved <- readRDS(config)$runtime
      if (!identical(saved[names(runtime)],runtime)) {
        extra <- panel_family_parent(original,"vanilla-current")
        fit_args <- c(args[!grepl("^--(output|data-root)=",args)], paste0("--output=",extra), paste0("--data-root=",data))
      }
    }
    if (!any(checked)) study_scheduler(study,"gls",entry,fit_args)
    else {
      pending <- index[!checked,]
      groups <- split(pending, interaction(pending$scenario,pending$method,drop=TRUE))
      for (g in groups) {
        override <- c(paste0("--scenario=",g$scenario[1]),paste0("--method=",g$method[1]),
                      paste0("--replicate=",paste(g$replicate,collapse=",")))
        study_scheduler(study,"gls",entry,c(fit_args[!grepl("^--(scenario|method|replicate)=",fit_args)], override))
      }
    }
  }
  message("Adaptive GLS")
  adaptive_study_entry(study,entry,args)
}
