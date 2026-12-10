# Rscript score_pems_paper90.R sa | posterior | report
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
project <- dirname(dirname(normalizePath(gsub("~+~"," ",script,fixed=TRUE))))
source(file.path(project, "scripts/environment.R"))
library(bdynets)
root <- file.path(Sys.getenv("PEMS_RESULTS_DIR",file.path(project,"results")),"workday_lag1_480_grid8_n20000_b15000")
bench <- file.path(Sys.getenv("PEMS_RESULTS_DIR",file.path(project,"results")),"benchmarks")
out <- file.path(root, "paper_figure")
dir.create(out, showWarnings = FALSE)
d <- readRDS(file.path(project, "data/workday-input.rds"))
test <- d$split$test
y <- as.vector(d$Y_raw[test, ])
ok <- as.vector(d$quality_mask[test, ])
stopifnot(sum(ok) == 51544L)

score <- function(method, mu, lo, hi, logp) {
  stopifnot(all(lengths(list(mu, lo, hi, logp)) == length(y)),
            all(is.finite(c(mu[ok], lo[ok], hi[ok], logp[ok]))), all(lo[ok] <= hi[ok]))
  error <- mu[ok] - y[ok]
  data.frame(Method = method, Cells = sum(ok), RMSE = sqrt(mean(error^2)),
             MAE = mean(abs(error)), NLP = -mean(logp[ok]),
             Coverage90 = 100 * mean(y[ok] >= lo[ok] & y[ok] <= hi[ok]),
             Width90 = mean(hi[ok] - lo[ok]))
}
check_frame <- function(z) {
  stopifnot(identical(as.integer(z$row), rep(test, ncol(d$Y))),
            identical(as.integer(z$series), rep(seq_len(ncol(d$Y)), each = length(test))),
            identical(z$valid, ok), all(z$observed[ok] == y[ok]))
}
same <- function(x, z) isTRUE(all.equal(as.numeric(x), as.numeric(z), tolerance = 1e-9))

run_posterior <- function(only = NULL) {
  fit <- readRDS(file.path(root, "fit_index.rds"))
  frames <- read.csv(file.path(root, "path_predictions.csv"))
  supports <- list(GLS = NULL, "GLSS (path)" = readRDS(file.path(root, "dss_expanded.rds"))$d)
  references <- list(GLS = subset(frames, model == "GLS"), "GLSS (path)" = subset(frames, model == "GLSS"))
  if (file.exists(file.path(root, "test_metrics.csv"))) {
    supports[["GLSS (edgewise)"]] <- readRDS(file.path(root, "edgewise/validation_selection.rds"))$selected
    z <- read.csv(file.path(root, "edgewise/predictions.csv"))
    references[["GLSS (edgewise)"]] <- z[z$model != "GLS", ]
  }
  for (method in names(supports)) {
    if (!is.null(only) && method != only) next
    cache <- file.path(out, paste0(gsub("[ ()]", "", method), "-90.rds"))
    ref <- references[[method]]
    check_frame(ref)
    if (file.exists(cache)) next
    multiplier <- supports[[method]]
    label <- if (method == "GLS") "GLS" else "GLSS"
    if (method == "GLSS (edgewise)" && all(multiplier == 1)) {
      multiplier <- NULL
      label <- "GLS"
    }
    pred <- predict(fit, rows = test, conditioning_rows = d$split$validation,
                    d = multiplier, label = label)
    z <- gls_forecast_summary(pred, d$Y, level = 0.90, quantile_type = 1L)
    stopifnot(identical(z$row, ref$row), identical(z$series, ref$series),
              same(z$mean_intensity[ok], ref$mean_intensity[ok]), same(z$log_score[ok], ref$log_score[ok]))
    saveRDS(score(method, z$mean_intensity, z$count_lower, z$count_upper, z$log_score), cache)
    rm(pred, z); gc()
  }
}

# Replay the original seeded filter at the validation-selected settings. Only
# the empirical quantile probabilities change. Verify rates and log masses.
run_sa <- function() {
  sa <- file.path(bench, "sa_pgss")
  cfg <- readRDS(file.path(sa, "settings.rds"))$cfg
  spec <- read.csv(file.path(sa, "selected_hyperparameters.csv"))
  ref <- readRDS(file.path(sa, "forecasts.rds"))
  stopifnot(identical(ref$rows, test), identical(as.character(spec$series), as.character(d$series_labels)))
  Y <- d$Y
  quality <- d$quality_mask
  provenance <- file.path(project, "scripts")
  cl <- parallel::makePSOCKcluster(4L)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, c("Y","quality","spec","cfg","provenance"), envir = environment())
  parallel::clusterEvalQ(cl, {
    assignments <- function(file, wanted) {
      for (expr in parse(file)) {
        if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
            is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% wanted) eval(expr, .GlobalEnv)
      }
    }
    assignments(file.path(provenance, "run_sa_pgss.R"),
                c("clamp","log_mean_exp","filter_one_edge"))
    assignments(file.path(provenance, "run_pems_sa_pgss.R"),
                c("systematic_resample","draw_predictive_counts","masked_prior","change_body"))
    filter90 <- change_body(filter_one_edge, FALSE)
    q90 <- function(x, probs, ...) {
      stopifnot(identical(probs, c(.025, .975)))
      stats::quantile(x, c(.05, .95), ...)
    }
    environment(filter90) <- list2env(list(rnbinom = draw_predictive_counts, quantile = q90),
                                       parent = .GlobalEnv)
    NULL
  })
  forecasts <- parallel::parLapplyLB(cl, seq_len(ncol(Y)), function(j) {
    edge_quality <<- quality[, j]
    z <- filter90(Y[, j], rep(NA_real_, nrow(Y)), spec[j, ], cfg$final_particles,
                  cfg$seed + 100000L + j, cfg)
    cbind(mean = z$Prediction, logp = z$LogPredictive, lo = z$Lower95, hi = z$Upper95)
  })
  col <- function(name) unlist(lapply(forecasts, function(z) z[, name]), use.names = FALSE)
  stopifnot(same(col("mean")[ok], ref$mean[ok]), same(col("logp")[ok], ref$log_score[ok]))
  saveRDS(score("sa-PGSS", col("mean"), col("lo"), col("hi"), col("logp")), file.path(out, "sa-90.rds"))
}

report <- function() {
  source(file.path(project, "scripts/evaluation.R"), local = TRUE)
  baseline_input <- readRDS(file.path(project, "data/benchmark-input.rds"))
  stopifnot(identical(baseline_input$split$test, test),
            identical(as.vector(baseline_input$quality_mask[test, ]), ok),
            all(baseline_input$Y_raw[test, ][ok] == y[ok]))
  methods <- c("PNAR(1)", "PNAR(2)")
  rates <- lapply(1:2, function(order) pnar_calendar(baseline_input, order)$mean_intensity)
  gwn <- read.csv(gzfile(file.path(bench, "gwn/test_rates.csv.gz")), check.names = FALSE)
  stopifnot(identical(gwn$row, test), identical(names(gwn)[-1], as.character(d$series_labels)))
  methods <- c(methods, "Graph WaveNet")
  rates[[3]] <- as.vector(as.matrix(gwn[-1]))
  poisson <- Map(function(method, mu) score(method, mu, qpois(.05, mu), qpois(.95, mu),
                                             dpois(y, mu, log = TRUE)), methods, rates)
  files <- c("GLS-90.rds", "GLSSpath-90.rds", "sa-90.rds")
  if (file.exists(file.path(root, "test_metrics.csv"))) files <- c(files, "GLSSedgewise-90.rds")
  tab <- do.call(rbind, c(lapply(file.path(out, files), readRDS), poisson))
  write.csv(tab, file.path(out, "pems-five-measures.csv"), row.names = FALSE)
  print(tab, row.names = FALSE, digits = 5)
}
switch(commandArgs(TRUE)[1], sa = run_sa(), posterior = run_posterior(),
       path = run_posterior("GLSS (path)"), report = report(),
       stop("Choose sa, posterior, or report."))
