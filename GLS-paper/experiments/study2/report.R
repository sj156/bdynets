# Paired summaries across independent replicates; MCMC diagnostics stay separate.
s2_summary <- function(rows, groups, metrics) {
  pieces <- list()
  for (metric in intersect(metrics, names(rows))) {
    keys <- interaction(lapply(rows[groups], function(x) addNA(factor(x))), drop = TRUE, lex.order = TRUE)
    for (ix in split(seq_len(nrow(rows)), keys)) {
      x <- rows[[metric]][ix]; finite <- is.finite(x); z <- x[finite]; n <- length(z)
      pieces[[length(pieces) + 1L]] <- data.frame(rows[ix[1L], groups, drop = FALSE],
        metric = metric, paired_n = length(ix), finite_n = n, nonfinite_n = sum(!finite),
        mean = if (any(!is.na(x))) mean(x, na.rm = TRUE) else NA_real_,
        sd = if (n > 1L && !any(is.infinite(x))) sd(z) else NA_real_,
        MCSE = if (n > 1L && !any(is.infinite(x))) sd(z) / sqrt(n) else NA_real_, row.names = NULL)
    }
  }
  s2_bind(pieces)
}
s2_report <- function(config) {
  dir.create(config$output, recursive = TRUE, showWarnings = FALSE)
  export <- function(rows, name) write.csv(rows, file.path(config$output, paste0(name, ".csv")), row.names = FALSE)
  records <- scores <- generation <- extra <- list()
  for (rep in config$reps) for (study in config$studies) {
    data_file <- file.path(s2_folder(config$data_root, rep, study), if(s2_flat(config)) "generation.rds" else "data.rds")
    meta <- if (file.exists(data_file)) readRDS(data_file) else NULL
    if (s2_flat(config) && identical(meta$status,"complete")) {
      files <- setNames(file.path(config$study_root,names(meta$hashes)),names(meta$hashes))
      if (!identical(s2_hash(files),meta$hashes)) stop("Frozen inputs changed: ",data_file)
    }
    if (!is.null(meta) && !identical(meta$identity$split_design, "rolling-half"))
      stop("Incompatible Study 2 split: ", data_file)
    if (!is.null(meta)) for (i in seq_along(meta$history)) generation[[length(generation) + 1L]] <-
      data.frame(study = study, replicate = rep, attempt = i,
                 seed = meta$history[[i]]$seed, status = meta$history[[i]]$status)
    for (group in c("gls", "competitors")) {
      root <- config[[paste0(group, "_root")]]
      folder <- s2_folder(root, rep, study)
      file <- file.path(folder, "worker.rds")
      saved <- if (file.exists(file)) readRDS(file) else NULL
      status <- if (is.null(saved)) "missing" else saved$status
      if (!is.null(saved) && (!identical(saved$data$hashes, meta$hashes) ||
          !identical(saved$data$seed, meta$seed) || saved$data$identity$profile != config$profile))
        stop("Results do not match frozen inputs: ", folder)
      if (status == "complete") {
        expected <- expand.grid(case = s2_cases(study, config$profile),
          method = c(s2_methods(group, study), if (group == "gls" && study == "signal") "glss"),
          stringsAsFactors = FALSE)
        value <- saved$scores
        key <- function(x) paste(x$case, x$method, sep = "/")
        if (anyDuplicated(key(value)) || !setequal(key(value), key(expected))) status <- "missing-methods"
        if (status == "complete") {
          scores[[length(scores) + 1L]] <- data.frame(study = study, replicate = rep,
            seed = meta$seed, group = group, value)
          if (study == "paired") for (name in c("recovery", "pair_recovery", "path",
              "chain_jaccard", "chains", "diagnostics")) {
            directories <- if (s2_flat(config)) unlist(lapply(s2_cases(study,config$profile),function(id)
              vapply(s2_methods(group,study),function(m) s2_method_dir(config,rep,folder,id,m,group),character(1)))) else folder
            paths <- list.files(directories, paste0("^", name, "[.]csv$"), recursive = TRUE, full.names = TRUE)
            for (p in paths) extra[[name]] <- c(extra[[name]], list(
              data.frame(study = study, replicate = rep, driver = group, read.csv(p))))
          }
        }
      }
      records[[length(records) + 1L]] <- data.frame(study = study, replicate = rep,
        group = group, status = status, path = folder,
        error = if (!is.null(saved$error)) saved$error else "")
    }
  }
  jobs <- s2_bind(records); export(jobs, "jobs"); export(s2_bind(generation), "generation")
  export(jobs[jobs$status != "complete", , drop = FALSE], "failures")
  if (any(jobs$status != "complete")) stop("Results are incomplete; inspect jobs.csv and failures.csv. No partial averages were published.")
  rows <- s2_bind(scores)
  metrics <- s2_primary_metrics
  rows <- rows[c("study", "replicate", "seed", "group", "case", "method", metrics)]
  export(rows, "forecast_by_replicate")
  export(s2_summary(rows, c("study", "case", "method"), metrics), "forecast_summary")
  differences <- list()
  for (study in config$studies) {
    z <- rows[rows$study == study, ]
    base <- z[z$method == if (study == "signal") "gls" else "dynamic_physical", ]
    z <- z[!z$method %in% base$method, ]
    ref <- match(paste(z$replicate, z$case), paste(base$replicate, base$case))
    stopifnot(!anyNA(ref))
    for (metric in metrics) z[[metric]] <- z[[metric]] - base[[metric]][ref]
    z$reference <- if (study == "signal") "gls" else "dynamic_physical"
    differences[[study]] <- z
  }
  paired <- s2_bind(differences); export(paired, "paired_by_replicate")
  export(s2_summary(paired, c("study", "case", "method", "reference"), metrics), "paired_summary")
  for (name in names(extra)) {
    tab <- s2_bind(extra[[name]]); export(tab, paste0(name, "_by_replicate"))
    numeric_columns <- names(tab)[vapply(tab, is.numeric, logical(1))]
    groups <- intersect(c("case_id", "method", "summary", "group"), names(tab))
    if (name == "recovery" && length(groups))
      export(s2_summary(tab, groups, setdiff(numeric_columns, c("replicate", "target", "source", "pair_id"))),
             paste0(name, "_summary"))
  }
  message("Wrote paired summaries and diagnostics to ", config$output)
}
