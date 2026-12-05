# Native R comparators; neural builders and training are shared with Study 1.
s2_competitor_code <- function(config) {
  env <- new.env(parent = globalenv())
  for (file in "neural-runtime.R")
    sys.source(file.path(dirname(config$here), "01-graph-error", file), envir = env)
  env
}
s2_scores <- function(panel, prediction) {
  mu <- prediction$mean; te <- panel$split$test; y <- panel$Y[te, , drop = FALSE]
  stopifnot(identical(dim(mu), dim(y)), all(is.finite(mu) & mu >= 0))
  s2_forecast_metrics(y, prediction)
}
s2_competitors <- function(config, rep, study, meta, folder) {
  data <- file.path(s2_folder(config$data_root, rep, study), "results")
  ids <- s2_cases(study,config$profile)
  panels <- if (s2_flat(config)) setNames(lapply(ids,function(id) {
    panel <- readRDS(s2_input(config,rep,data,id))
    if (study == "signal") {
      panel$pre_history <- matrix(round(expm1(panel$X_raw[1L,]*panel$scale+panel$center)),nrow=1L)
      panel$truth_lambda <- panel$lambda
    }
    panel
  }),ids) else
    s2_panels(config, data, study, meta$seed)
  code <- s2_competitor_code(config); native <- NULL; rows <- list()
  for (id in names(panels)) for (method in s2_selected(config, study)) {
    panel <- panels[[id]]
    seed <- as.integer(meta$seed + match(method, s2_methods("competitors", study)) * 311L)
    neural <- method %in% c("stgcn", "graph-wavenet")
    if (neural && is.null(native)) native <- code$study1_torch_runtime()
    identity <- list(runtime = config$runtime, data = meta$hashes, method = method, case = id,
                     seed = seed, profile = config$profile, torch = if (neural) native,
                     glmnet = if (method == "lasso") as.character(utils::packageVersion("glmnet")))
    out <- s2_method_dir(config,rep,folder,id,method)
    rows[[paste(id, method)]] <- s2_stage(out, identity, function() {
      if (method == "lasso") {
        scripts <- file.path(dirname(config$here), "directed-grid", "paired-panel", "scripts")
        if (study == "signal") {
          env <- new.env(parent = globalenv())
          sys.source(file.path(scripts, "fit_lasso.R"), envir = env)
          panel$pairs <- bdynets::gls_all_pairs(panel$graph)
          fit <- env$fit_grid_lasso(panel)
          s2_save(fit, file.path(out, "fit.rds"))
          pred <- bdynets::poisson_count_forecast(panel$Y[panel$split$test, , drop = FALSE], fit$mu_test)
          return(data.frame(case = id, method = method, s2_scores(panel, pred)))
        }
        input <- s2_input(config,rep,data,id)
        s2_script(file.path(scripts, "fit_lasso.R"), c(input, out), file.path(out, "fit.log"))
        s2_script(file.path(scripts, "score_grid.R"),
          c(input, file.path(out, "fit.rds"), file.path(out, "score.rds")), file.path(out, "score.log"))
        score <- readRDS(file.path(out, "score.rds"))$scores
        stopifnot(nrow(score) == 1L)
        return(data.frame(case = id, method = method,
          score[s2_primary_metrics]))
      }
      prediction <- if (neural) {
        bdynets::gls_neural_forecast(method, panel, config$profile, seed, out)
      } else if (method == "pooled-pnar") {
        bdynets::gls_pnar_forecast(panel$Y, panel$graph, panel$covariates,
          panel$split$train, panel$split$test, order = 1L, pooled = TRUE,
          standardize = FALSE, pre_history = panel$pre_history)
      } else if (method == "sa-pgss") {
        args <- list(Y = panel$Y, train = panel$split$train, validation = panel$split$validation,
                     test = panel$split$test, seed = seed)
        if (config$profile == "smoke") args <- c(args, list(
          grid = expand.grid(discount = c(.8, .95), phi = .8, sigma = .15),
          tuning_particles = 30L, particles = 80L))
        pred <- do.call(bdynets::gls_sa_pgss, args)
        s2_save(list(selected = pred$selected, validation_scores = pred$validation_scores,
                     settings = pred$provenance), file.path(out, "tuning.rds"))
        pred
      } else {
        fun <- function(name) getFromNamespace(paste0(".gls_study_", name), "bdynets")
        raw <- if (study == "signal") panel$X_raw else
          log1p(rbind(tail(panel$pre_history, 1L), head(panel$Y, -1L)))
        X <- fun("standardize_from_train")(raw, panel$split$train)$X
        fit <- fun("fit_pnar")(panel$Y, X, panel$covariates, panel$split$train, panel$graph$W,
                               if (method == "pnar1") 1L else 2L)
        pred <- fun("predict_pnar")(fit, panel$split$test, bdynets::gls_study_control(config$profile, seed = seed))
        bdynets::poisson_count_forecast(panel$Y[panel$split$test,,drop=FALSE], pred$mean)
      }
      s2_save(prediction, file.path(out, "forecast.rds"))
      data.frame(case = id, method = method, s2_scores(panel, prediction))
    })
  }
  s2_bind(rows)
}
