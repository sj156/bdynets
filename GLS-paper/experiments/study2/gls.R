# Existing scientific fitters; this file only supplies frozen inputs and budgets.
s2_gls <- function(config, rep, study, meta, folder) {
  source_root <- file.path(dirname(config$here), "directed-grid")
  data <- file.path(s2_folder(config$data_root, rep, study), "results")
  key <- list(runtime = config$runtime, data = meta$hashes, profile = config$profile, seed = meta$seed)
  if (study == "signal") {
    return(s2_stage(file.path(folder, "gls"), key, function() {
      out <- file.path(folder, "gls")
      for (name in c("inputs", "benchmark_data")) {
        if (!dir.exists(file.path(out, name)) && !file.copy(file.path(data, name), out, recursive = TRUE))
          stop("Could not copy frozen ", name)
      }
      if (!file.exists(file.path(out, "input_manifest.csv")))
        stopifnot(file.copy(file.path(data, "input_manifest.csv"), out))
      env <- new.env(parent = globalenv())
      sys.source(file.path(source_root, "signal-strength", "run_arms.R"), envir = env)
      env$fit_signal_gls(out, env$read_signal_panel(out, meta$seed, config$profile), fit_model = s2_signal_fit)
      scores <- read.csv(file.path(out, "tables", "gls_performance.csv"))
      data.frame(case = sprintf("signal_%.2f", scores$signal), method = tolower(scores$Model),
        scores[s2_primary_metrics], test_deviance = scores$PoissonDeviance, intensity_RMSE = scores$RMSEIntensity)
    }))
  }
  scripts <- file.path(source_root, "paired-panel", "scripts")
  rows <- list()
  for (id in s2_cases(study)) for (method in s2_methods("gls", study)) {
    out <- file.path(folder, "fits", id, method)
    rows[[paste(id, method)]] <- s2_stage(out, c(key, list(case = id, method = method)), function() {
      input <- file.path(data, "inputs", paste0(id, ".rds"))
      s2_script(file.path(scripts, "fit_grid.R"),
        c(input, out, method, if (config$profile == "full") "formal" else "smoke", "learn"),
        file.path(out, "fit.log"))
      s2_script(file.path(scripts, "score_grid.R"),
        c(input, file.path(out, "fit.rds"), file.path(out, "score.rds")), file.path(out, "score.log"))
      score <- readRDS(file.path(out, "score.rds"))$scores
      score <- score[score$summary == "paired_1se", ]
      stopifnot(nrow(score) == 1L)
      data.frame(case = id, method = method, score[c(s2_primary_metrics, "legacy_count_MAE", "test_deviance", "intensity_RMSE", "retained_pairs")])
    })
  }
  s2_bind(rows)
}
