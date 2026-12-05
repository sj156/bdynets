# Existing scientific fitters; this file only supplies frozen inputs and budgets.
s2_gls <- function(config, rep, study, meta, folder) {
  source_root <- file.path(dirname(config$here), "directed-grid")
  data <- file.path(s2_folder(config$data_root, rep, study), "results")
  key <- list(runtime = config$runtime, data = meta$hashes, profile = config$profile, seed = meta$seed)
  if (study == "signal") {
    if (s2_flat(config)) {
      env <- new.env(parent=globalenv())
      sys.source(file.path(source_root,"signal-strength","run_arms.R"),env)
      saved <- readRDS(file.path(dirname(data),"design.rds"))
      rows <- lapply(s2_cases(study,config$profile),function(id) {
        out <- s2_method_dir(config,rep,folder,id,"gls")
        s2_stage(out,c(key,list(case=id)),function() {
          input <- readRDS(s2_input(config,rep,data,id))
          view <- c(list(simulation=input[setdiff(names(input),c("split","covariates"))]),input[c("split","covariates")])
          one <- saved
          one$views <- list(view)
          env$fit_signal_gls(out,one,fit_model=s2_signal_fit,criterion=config$dss_loss,
            input_file=s2_input(config,rep,data,id),arm_directory=function(signal) out)
          scores <- read.csv(file.path(out,"tables","gls_performance.csv"))
          data.frame(case=id,method=tolower(scores$Model),setNames(scores[unname(s2_metric_names)],s2_primary_metrics))
        })
      })
      return(s2_bind(rows))
    }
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
      env$fit_signal_gls(out, env$read_signal_panel(out, meta$seed, config$profile), fit_model = s2_signal_fit, criterion = config$dss_loss)
      scores <- read.csv(file.path(out, "tables", "gls_performance.csv"))
      data.frame(case = sprintf("signal_%.2f", scores$signal), method = tolower(scores$Model),
        setNames(scores[unname(s2_metric_names)], s2_primary_metrics))
    }))
  }
  scripts <- file.path(source_root, "paired-panel", "scripts")
  rows <- list()
  for (id in s2_cases(study)) for (method in s2_methods("gls", study)) {
    out <- s2_method_dir(config,rep,folder,id,method)
    rows[[paste(id, method)]] <- s2_stage(out, c(key, list(case = id, method = method)), function() {
      input <- s2_input(config,rep,data,id)
      s2_script(file.path(scripts, "fit_grid.R"),
        c(input, out, method, if (config$profile == "full") "formal" else "smoke", "learn"),
        file.path(out, "fit.log"))
      s2_script(file.path(scripts, "score_grid.R"),
        c(input, file.path(out, "fit.rds"), file.path(out, "score.rds"), config$dss_loss), file.path(out, "score.log"))
      score <- readRDS(file.path(out, "score.rds"))$scores
      score <- score[score$summary == "paired_1se", ]
      stopifnot(nrow(score) == 1L)
      data.frame(case = id, method = method, score[s2_primary_metrics])
    })
  }
  s2_bind(rows)
}
