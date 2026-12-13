# Study 1 and Study 3 share the normal generator, scheduler, fitting routine and
# score definitions. Only the baseline prior and the output location change.
adaptive_study_entry <- function(study, entry, args) {
  flag <- function(key, default) {
    prefix <- paste0("--", key, "=")
    found <- args[startsWith(args, prefix)]
    if (length(found) > 1L) stop("Repeated --", key)
    if (length(found)) substring(found, nchar(prefix) + 1L) else default
  }
  action <- flag("action", "plan")
  if (!action %in% c("plan", "data", "run", "report")) stop("Choose plan, data, run or report.")
  if (action == "data") return(study_scheduler(study, "gls", entry, args))
  case <- study_cases[study]
  original <- path.expand(flag("output", file.path(dirname(dirname(entry)), "results")))
  data <- path.expand(flag("data-root", original))
  adaptive <- if (flat_results()) file.path(dirname(original), "adaptive", basename(original)) else
    file.path(original, "adaptive")
  if (identical(normalizePath(data, mustWork = FALSE), normalizePath(adaptive, mustWork = FALSE)))
    stop("Shared data and adaptive fits must have separate directories.")
  previous <- options(bdynets.study.baseline_pooling = "adaptive")
  on.exit(options(previous))
  message("Adaptive GLS: regularized global-local pooling of the series intercepts.")
  if (action == "report") {
    if (any(grepl("^--(scenario|replicate|method|discount-range|discount-grid)=", args)))
      stop("The report covers the entire study. Omit scenario, replicate, method and discount options.")
    shared <- file.path(dirname(dirname(entry)), "experiments")
    return(adaptive_panel_report(case, study_case_root(data, case), study_case_root(original, case),
      study_case_root(adaptive, case), flag("profile", "full"), flag("seed", if (study == 1L) "200426" else "200425"),
      shared, args[!startsWith(args, "--action=")]))
  }
  fit_args <- args[!grepl("^--(output|data-root)=", args)]
  study_scheduler(study, "gls", entry, c(fit_args, paste0("--output=", adaptive), paste0("--data-root=", data)))
}

# Read compact scored artifacts without loading or moving any draw chunks.
# The historical fit and the adaptive fit may come from different package builds.
adaptive_panel_report <- function(case, data, vanilla, adaptive, profile, seed, shared, args) {
  for (file in c("designs.R", "methods.R", "external.R", "workflow.R")) source(file.path(shared, file), local = TRUE)
  cli_options(args)
  manifest <- utils::read.csv(file.path(data, "panels.csv"), stringsAsFactors = FALSE)
  config <- readRDS(file.path(data, "config.rds"))
  if (!identical(config$profile, profile) || !identical(config$case, case) ||
      !identical(config$seed, as.integer(seed))) stop("Report options differ from the frozen panels.")
  data_id <- digest::digest(config, algo = "sha256")
  roots <- c(vanilla = vanilla, adaptive = adaptive,
             vanilla_current = file.path(dirname(vanilla), "vanilla-current", basename(vanilla)))
  configs <- lapply(roots, function(root) {
    path <- file.path(root, "config.rds")
    if (!file.exists(path)) return(NULL)
    z <- readRDS(path)
    if (!identical(z[c("case", "profile", "seed", "generator_id")],
                   config[c("case", "profile", "seed", "generator_id")]) ||
        (!identical(root, data) && !identical(z$data_config_id, data_id)))
      stop("Results and frozen data use different study configurations: ", root)
    z
  })
  if (is.null(configs$adaptive) || !identical(configs$adaptive$runtime$baseline_pooling, "adaptive"))
    stop("Run adaptive GLS before reporting: ", adaptive)
  if (!is.null(configs$vanilla$runtime$baseline_pooling)) stop("Unexpected pooled-model reference: ", vanilla)
  lock <- job_lock(file.path(adaptive, ".report-lock"), timeout = Inf)
  on.exit(filelock::unlock(lock), add = TRUE)
  methods <- experiment_catalog[[case]]$arms$gls
  rows <- list()
  jobs <- list()
  versions <- list()
  for (i in seq_len(nrow(manifest))) {
    p <- manifest[i, ]; rel <- study_rep_path(case, p$scenario, p$replicate)
    d <- file.path(data, rel)
    if (!file.exists(file.path(d,"panel-info.rds")))
      stop("Job input differs from its generated panel: missing panel record in ",d)
    info <- check_panel_info(file.path(d, "panel-info.rds"), study_input(d, case, p$scenario),
      case, p$scenario, as.integer(p$replicate), experiment_panel_seed(case, profile, as.integer(p$replicate), config$seed), profile)
    panel_id <- panel_identity(info)
    for (method in methods) {
      baseline_protocol <- NULL
      for (model in c("vanilla", "adaptive")) {
        source_model <- model
        path <- file.path(roots[[model]], rel, method, "job.rds")
        job <- if (file.exists(path)) readRDS(path)
        if (model == "vanilla" && !identical(job$status, "complete")) {
          other <- file.path(roots[["vanilla_current"]], rel, method, "job.rds")
          if (file.exists(other)) {
            source_model <- "vanilla_current"
            path <- other
            job <- readRDS(other)
          }
        }
        status <- if (is.null(job)) "pending" else job$status
        jobs[[length(jobs) + 1L]] <- data.frame(scenario = p$scenario, replicate = p$replicate,
          model = model, method = method, status = status, runtime = NA_character_,
          detail = if (is.null(job$detail)) "" else job$detail)
        if (!identical(status, "complete")) next
        id <- job$identity
        # Explicitly record the runtime of the baseline fit. Historical package
        # versions may use a different transition kernel for the same posterior.
        jobs[[length(jobs)]]$runtime <- id$runtime
        expected_seed <- info$seed + match(method, experiment_catalog[[case]]$methods) * 311L
        if (!identical(job$panel_md5, panel_id))
          stop("Job input differs from its generated panel: ",path)
        if (!identical(job$method, method) ||
            !identical(job$method_seed, expected_seed) || !identical(job$scenario, p$scenario) ||
            !identical(job$replicate, as.integer(p$replicate)) || !identical(job$profile, profile) ||
            !identical(id$runtime, digest::digest(configs[[source_model]]$runtime, algo = "sha256")) ||
            !identical(job$record_id, digest::digest(job[setdiff(names(job), "record_id")], algo = "sha256")) ||
            !identical(job$fit_id, digest::digest(id, algo = "sha256"))) stop("Invalid saved job: ", path)
        protocol <- id[c("seed", "profile", "chain_schedule", "discount_grid")]
        if (model == "vanilla") baseline_protocol <- protocol
        else if (!is.null(baseline_protocol) && !identical(protocol, baseline_protocol))
          stop("Incompatible MCMC schedules or discount grids for ", path)
        group_key <- paste(source_model, method)
        group <- id[setdiff(names(id), c("seed", "controls"))]
        if (!is.null(versions[[group_key]]) && !identical(versions[[group_key]], group))
          stop("Incompatible saved method versions across panels: ", group_key)
        versions[[group_key]] <- group
        rows[[length(rows) + 1L]] <- data.frame(model = model, runtime = id$runtime, panel_md5 = panel_id, job$scores)
      }
    }
  }
  if (!length(rows)) stop("No completed fits available.")
  scores <- do.call(rbind, rows)
  key <- c("case", "scenario", "replicate", "panel_md5", "method", "window", "metric", "cells")
  if (anyDuplicated(scores[c("model", key)])) stop("Duplicate panel score.")
  paired <- merge(scores[scores$model == "adaptive", c(key, "value", "runtime")], scores[scores$model == "vanilla", c(key, "value", "runtime")],
                  by = key, suffixes = c("_adaptive", "_vanilla"))
  paired$difference <- paired$value_adaptive - paired$value_vanilla
  by <- c("case", "scenario", "method", "window", "metric", "runtime_vanilla", "runtime_adaptive")
  intervals <- split(seq_len(nrow(paired)), interaction(paired[by], drop = TRUE))
  summary <- do.call(rbind, lapply(intervals, function(ix) {
    x <- paired$difference[ix]
    data.frame(paired[ix[1L], by], paired_n = length(x), finite_n = sum(is.finite(x)),
       difference = if (all(is.finite(x))) mean(x) else NA_real_,
       mcse = if (length(x) > 1L && all(is.finite(x))) stats::sd(x)/sqrt(length(x)) else NA_real_)
  }))
  if (is.null(summary)) summary <- data.frame(paired[FALSE, by], paired_n = integer(), finite_n = integer(), difference = numeric(), mcse = numeric())
  out <- file.path(adaptive, "reports"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write_table(do.call(rbind, jobs), file.path(out, "jobs.csv"))
  write_table(scores, file.path(out, "comparison.csv"))
  write_table(paired, file.path(out, "paired-replicates.csv"))
  write_table(summary, file.path(out, "paired.csv"))
  message(nrow(paired), " matched score rows. Reports: ", out)
}
