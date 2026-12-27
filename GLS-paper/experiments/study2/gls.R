# Existing scientific fitters; this file only supplies frozen inputs and budgets.
s2_gls <- function(config, rep, study, meta, folder,
                   cases = s2_cases(study, config$profile),
                   methods = s2_selected(config, study)) {
  source_root <- file.path(dirname(config$here), "directed-grid")
  data <- file.path(s2_folder(config$data_root, rep, study), "results")
  key <- list(backend = "cpp", likelihood = bdynets:::.gls_launcher_model(), selection=bdynets:::.gls_launcher_selection(), dss_weight = "fisher", runtime = config$runtime, data = meta$hashes, profile = config$profile, seed = meta$seed)
  if (isTRUE(config$adaptive)) {
    if (!exists(".gls_study_collapsed_step",envir=asNamespace("bdynets"),inherits=FALSE))
      stop("Install the current bdynets checkout for adaptive intercepts and series-specific calendar coefficients.")
    key$model <- "adaptive"
    key$specification <- "adaptive-hierarchical-calendar-v3"
  }
  stage <- function(folder,identity,work) s2_stage(folder,identity,work,
    reuse_vanilla=isTRUE(config$family) && !isTRUE(config$adaptive))
  if (study == "signal") {
    method <- methods
    fit_signal <- function(env, directory, saved, ...) {
      if (isTRUE(config$adaptive)) {
        saved$control$baseline_pooling <- bdynets::gls_study_control("smoke", baseline_pooling="adaptive")$baseline_pooling
      }
      env$fit_signal_gls(directory, saved, fit_model=s2_signal_fit, criterion=config$dss_loss, ...)
      scores <- read.csv(file.path(directory, "tables", "gls_performance.csv"))
      if (isTRUE(config$adaptive)) scores$Model <- paste0("adaptive_", scores$Model)
      data.frame(case=sprintf("signal_%.2f", scores$signal), method=tolower(scores$Model),
        setNames(scores[unname(s2_metric_names)], s2_primary_metrics))
    }
    if (s2_flat(config)) {
      env <- new.env(parent=globalenv())
      sys.source(file.path(source_root,"signal-strength","run_arms.R"),env)
      saved <- readRDS(file.path(dirname(data),"design.rds"))
      rows <- lapply(cases,function(id) {
        out <- s2_method_dir(config,rep,folder,id,method)
        stage(out,c(key,list(case=id)),function() {
          input <- readRDS(s2_input(config,rep,data,id))
          view <- c(list(simulation=input[setdiff(names(input),c("split","covariates"))]),input[c("split","covariates")])
          one <- saved
          one$views <- list(view)
          fit_signal(env, out, one, input_file=s2_input(config,rep,data,id),
                     arm_directory=function(signal) out)
        })
      })
      return(s2_bind(rows))
    }
    return(stage(file.path(folder, method), key, function() {
      out <- file.path(folder, method)
      for (name in c("inputs", "benchmark_data")) {
        if (!dir.exists(file.path(out, name)) && !file.copy(file.path(data, name), out, recursive = TRUE))
          stop("Could not copy frozen ", name)
      }
      if (!file.exists(file.path(out, "input_manifest.csv")))
        stopifnot(file.copy(file.path(data, "input_manifest.csv"), out))
      env <- new.env(parent = globalenv())
      sys.source(file.path(source_root, "signal-strength", "run_arms.R"), envir = env)
      fit_signal(env, out, env$read_signal_panel(out, meta$seed, config$profile))
    }))
  }
  scripts <- file.path(source_root, "paired-panel", "scripts")
  rows <- list()
  for (id in cases) for (method in methods) {
    out <- s2_method_dir(config,rep,folder,id,method)
    rows[[paste(id, method)]] <- stage(out, c(key, list(case = id, method = method)), function() {
      input <- s2_input(config,rep,data,id)
      s2_script(file.path(scripts, "fit_grid.R"),
        c(input, out, method, if (config$profile == "full") "formal" else "smoke", "learn"),
        file.path(out, "fit.log"))
      s2_script(file.path(scripts, "score_grid.R"),
        c(input, file.path(out, "fit.rds"), file.path(out, "score.rds"), config$dss_loss), file.path(out, "score.log"))
      score <- readRDS(file.path(out, "score.rds"))$scores
      score <- score[score$summary == (if (key$selection == "dss") "paired_1se" else "continuous"), ]
      stopifnot(nrow(score) == 1L)
      data.frame(case = id, method = method, score[s2_primary_metrics])
    })
  }
  s2_bind(rows)
}
