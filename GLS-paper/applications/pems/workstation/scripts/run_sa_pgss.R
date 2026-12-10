#!/usr/bin/env Rscript

# Paper-based reimplementation of the state-augmented Poisson-gamma
# state-space model (sa-PGSS) of Irie, Glynn and Aktekin (2022).
#
# This is not author-released software.  It implements the model equations
# with a bootstrap particle filter, independently for each directed edge.
# The logit discount state follows a stationary AR(1).  Its hyperparameters
# are selected edge by edge using only the configured validation block.
# The final reported forecasts are rolling one-step-ahead forecasts: each
# test outcome is scored before it is used to update the filter.

args <- commandArgs(trailingOnly = TRUE)
value_arg <- function(prefix, default = NULL) {
  z <- grep(paste0("^", prefix, "="), args, value = TRUE)
  if (length(z)) sub(paste0("^", prefix, "="), "", z[1L]) else default
}
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", script_arg[1L]), mustWork = TRUE)
project_dir <- dirname(dirname(script_path))
default_result_dir <- file.path(project_dir, "output",
  if ("--smoke" %in% args) "smoke_validation" else
    if ("--quick" %in% args) "quick" else "full")
result_dir <- normalizePath(value_arg("--result-dir", default_result_dir),
                            mustWork = TRUE)
data_dir <- file.path(result_dir, "benchmark_data")
output_dir <- file.path(result_dir, "sa_pgss_benchmark")
table_dir <- file.path(result_dir, "tables")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

cfg <- list(
  signals = c(0, 0.1, 0.2),
  train_end = 1200L,
  validation_end = 1500L,
  total = 1800L,
  prior_shape = 1,
  prior_window = 24L,
  tuning_particles = 300L,
  final_particles = 2000L,
  seed = 20260912L,
  discount_centres = c(0.70, 0.75, 0.80, 0.90, 0.95, 0.98, 0.995),
  ar_coefficients = c(0.50, 0.80, 0.95),
  innovation_sds = c(0.02, 0.05, 0.15, 0.30)
)

signal_arg <- value_arg("--signals", if ("--smoke" %in% args) "0.10" else
  if ("--quick" %in% args) "0,0.20" else "0,0.10,0.20")
cfg$signals <- as.numeric(strsplit(signal_arg, ",", fixed = TRUE)[[1L]])
split_file <- file.path(data_dir, "chronological_split.csv")
if (file.exists(split_file)) {
  split_table <- read.csv(split_file, stringsAsFactors = FALSE)
  cfg$train_end <- split_table$end[split_table$block == "training"]
  cfg$validation_end <- split_table$end[split_table$block == "validation"]
  cfg$total <- split_table$end[split_table$block == "test"]
}
if ("--smoke" %in% args || "--quick" %in% args) {
  cfg$tuning_particles <- 40L
  cfg$final_particles <- 120L
  cfg$discount_centres <- c(0.80, 0.95)
  cfg$ar_coefficients <- c(0.80, 0.95)
  cfg$innovation_sds <- c(0.05, 0.15)
}

clamp <- function(x, lower, upper) pmin(pmax(x, lower), upper)

log_mean_exp <- function(x) {
  centre <- max(x)
  centre + log(mean(exp(x - centre)))
}

systematic_resample <- function(weight) {
  n <- length(weight)
  u <- (runif(1L) + 0:(n - 1L)) / n
  cs <- cumsum(weight)
  cs[n] <- 1
  pmin(findInterval(u, cs) + 1L, n)
}

poisson_deviance <- function(y, mu) {
  mu <- pmax(mu, 1e-12)
  2 * (ifelse(y == 0, 0, y * log(y / mu)) - (y - mu))
}

read_scenario <- function(signal) {
  tag <- sprintf("%.2f", signal)
  counts <- read.csv(
    file.path(data_dir, paste0("counts_signal_", tag, ".csv")),
    check.names = FALSE)
  intensity <- read.csv(
    file.path(data_dir, paste0("intensity_signal_", tag, ".csv")),
    check.names = FALSE)
  list(
    time = counts[[1L]],
    edges = names(counts)[-1L],
    Y = as.matrix(counts[, -1L, drop = FALSE]),
    intensity = as.matrix(intensity[, -1L, drop = FALSE])
  )
}

# Return the validation log predictive density separately for every edge.
# The predictive density is the equally weighted mixture of the particles'
# negative-binomial densities before observing y_t.
tune_one_candidate <- function(Y, spec, particles, seed, cfg) {
  set.seed(seed)
  TT <- cfg$validation_end
  k <- ncol(Y)
  score <- numeric(k)
  prior_mean <- pmax(colMeans(Y[seq_len(cfg$prior_window), , drop = FALSE]), 0.1)
  mu <- qlogis(spec$discount_centre)
  stationary_sd <- spec$innovation_sd / sqrt(1 - spec$ar_coefficient^2)

  for (edge in seq_len(k)) {
    aa <- rep(cfg$prior_shape, particles)
    bb <- aa / prior_mean[edge]
    z <- rnorm(particles, mu, stationary_sd)

    for (tt in seq_len(TT)) {
      z <- rnorm(
        particles,
        mu + spec$ar_coefficient * (z - mu),
        spec$innovation_sd)
      discount <- clamp(plogis(z), 1e-5, 1 - 1e-5)
      prior_shape <- discount * aa
      prior_rate <- discount * bb
      loglik <- dnbinom(
        Y[tt, edge], size = prior_shape,
        prob = prior_rate / (prior_rate + 1), log = TRUE)
      if (tt > cfg$train_end) score[edge] <- score[edge] + log_mean_exp(loglik)

      centre <- max(loglik)
      weight <- exp(loglik - centre)
      weight <- weight / sum(weight)
      aa <- prior_shape + Y[tt, edge]
      bb <- prior_rate + 1
      index <- systematic_resample(weight)
      aa <- aa[index]
      bb <- bb[index]
      z <- z[index]
    }
  }

  score / (cfg$validation_end - cfg$train_end)
}

tune_discount_process <- function(Y, signal, cfg) {
  grid <- expand.grid(
    discount_centre = cfg$discount_centres,
    ar_coefficient = cfg$ar_coefficients,
    innovation_sd = cfg$innovation_sds,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE)
  message(sprintf(
    "[sa-PGSS q=%.2f] validation tuning: %d candidates, %d particles",
    signal, nrow(grid), cfg$tuning_particles))
  started <- Sys.time()

  worker <- function(index) {
    spec <- grid[index, , drop = FALSE]
    score <- tune_one_candidate(
      Y, spec, cfg$tuning_particles,
      cfg$seed + as.integer(1000 * signal) + 10000L * index, cfg)
    list(index = index, score = score)
  }

  cores <- max(1L, min(4L, parallel::detectCores(logical = FALSE) - 1L))
  if (.Platform$OS.type == "windows") cores <- 1L
  results <- parallel::mclapply(seq_len(nrow(grid)), worker, mc.cores = cores)
  scores <- do.call(rbind, lapply(results, `[[`, "score"))
  best_index <- apply(scores, 2L, which.max)
  selected <- grid[best_index, , drop = FALSE]
  selected$edge <- colnames(Y)
  selected$validation_log_score <- scores[cbind(best_index, seq_len(ncol(Y)))]
  selected$candidate_index <- best_index
  selected <- selected[, c(
    "edge", "discount_centre", "ar_coefficient", "innovation_sd",
    "validation_log_score", "candidate_index")]

  grid_scores <- do.call(rbind, lapply(seq_len(nrow(grid)), function(index) {
    data.frame(
      candidate_index = index,
      grid[index, , drop = FALSE],
      mean_validation_log_score = mean(scores[index, ]),
      min_edge_validation_log_score = min(scores[index, ]))
  }))
  message(sprintf(
    "[sa-PGSS q=%.2f] tuning completed in %.1f seconds",
    signal, as.numeric(difftime(Sys.time(), started, units = "secs"))))
  list(selected = selected, grid_scores = grid_scores)
}

filter_one_edge <- function(y, truth, spec, particles, edge_seed, cfg) {
  set.seed(edge_seed)
  TT <- length(y)
  test_rows <- (cfg$validation_end + 1L):cfg$total
  H <- length(test_rows)
  prior_mean <- max(mean(y[seq_len(cfg$prior_window)]), 0.1)
  mu <- qlogis(spec$discount_centre)
  stationary_sd <- spec$innovation_sd / sqrt(1 - spec$ar_coefficient^2)
  aa <- rep(cfg$prior_shape, particles)
  bb <- aa / prior_mean
  z <- rnorm(particles, mu, stationary_sd)

  prediction <- lower <- upper <- log_score <- ess_fraction <- numeric(H)
  discount_mean <- numeric(H)
  test_index <- 0L

  for (tt in seq_len(TT)) {
    z <- rnorm(
      particles,
      mu + spec$ar_coefficient * (z - mu),
      spec$innovation_sd)
    discount <- clamp(plogis(z), 1e-5, 1 - 1e-5)
    prior_shape <- discount * aa
    prior_rate <- discount * bb
    loglik <- dnbinom(
      y[tt], size = prior_shape,
      prob = prior_rate / (prior_rate + 1), log = TRUE)

    if (tt > cfg$validation_end) {
      test_index <- test_index + 1L
      prediction[test_index] <- mean(prior_shape / prior_rate)
      log_score[test_index] <- log_mean_exp(loglik)
      predictive_draw <- rnbinom(
        particles, size = prior_shape,
        prob = prior_rate / (prior_rate + 1))
      limits <- unname(quantile(
        predictive_draw, c(0.025, 0.975), type = 1, names = FALSE))
      lower[test_index] <- limits[1L]
      upper[test_index] <- limits[2L]
      discount_mean[test_index] <- mean(discount)
    }

    centre <- max(loglik)
    weight <- exp(loglik - centre)
    weight <- weight / sum(weight)
    if (tt > cfg$validation_end) {
      ess_fraction[test_index] <- 1 / sum(weight^2) / particles
    }
    aa <- prior_shape + y[tt]
    bb <- prior_rate + 1
    index <- systematic_resample(weight)
    aa <- aa[index]
    bb <- bb[index]
    z <- z[index]
  }

  data.frame(
    Time = test_rows,
    Observed = y[test_rows],
    TrueIntensity = truth[test_rows],
    Prediction = prediction,
    Lower95 = lower,
    Upper95 = upper,
    LogPredictive = log_score,
    PosteriorMeanDiscount = discount_mean,
    ParticleESSFraction = ess_fraction)
}

run_scenario <- function(signal, cfg) {
  scenario <- read_scenario(signal)
  tuning <- tune_discount_process(scenario$Y, signal, cfg)
  write.csv(
    transform(tuning$selected, signal = signal),
    file.path(output_dir, sprintf("selected_hyperparameters_signal_%.2f.csv", signal)),
    row.names = FALSE)
  write.csv(
    transform(tuning$grid_scores, signal = signal),
    file.path(output_dir, sprintf("validation_grid_signal_%.2f.csv", signal)),
    row.names = FALSE)

  message(sprintf(
    "[sa-PGSS q=%.2f] final rolling filter: %d edges, %d particles",
    signal, ncol(scenario$Y), cfg$final_particles))
  started <- Sys.time()
  edge_results <- vector("list", ncol(scenario$Y))
  for (edge in seq_len(ncol(scenario$Y))) {
    edge_results[[edge]] <- filter_one_edge(
      scenario$Y[, edge], scenario$intensity[, edge],
      tuning$selected[edge, ], cfg$final_particles,
      cfg$seed + as.integer(1000 * signal) + 100000L + edge, cfg)
    edge_results[[edge]]$Edge <- scenario$edges[edge]
  }
  prediction <- do.call(rbind, edge_results)
  prediction$signal <- signal
  prediction$Model <- "sa-PGSS (paper-based reproduction)"
  prediction <- prediction[, c(
    "signal", "Model", "Time", "Edge", "Observed", "TrueIntensity",
    "Prediction", "Lower95", "Upper95", "LogPredictive",
    "PosteriorMeanDiscount", "ParticleESSFraction")]

  performance <- data.frame(
    signal = signal,
    Model = "sa-PGSS (paper-based reproduction)",
    RMSEIntensity = sqrt(mean((prediction$Prediction - prediction$TrueIntensity)^2)),
    PoissonDeviance = mean(poisson_deviance(
      prediction$Observed, prediction$Prediction)),
    MAECount = mean(abs(prediction$Prediction - prediction$Observed)),
    LogScore = mean(prediction$LogPredictive),
    Coverage95 = mean(
      prediction$Observed >= prediction$Lower95 &
        prediction$Observed <= prediction$Upper95),
    Width95 = mean(prediction$Upper95 - prediction$Lower95),
    MeanParticleESSFraction = mean(prediction$ParticleESSFraction),
    RuntimeSeconds = as.numeric(difftime(Sys.time(), started, units = "secs")),
    Particles = cfg$final_particles)
  message(sprintf(
    paste0("[sa-PGSS q=%.2f] RMSE=%.4f, deviance=%.4f, ",
           "log score=%.4f, coverage=%.3f, elapsed=%.1f seconds"),
    signal, performance$RMSEIntensity, performance$PoissonDeviance,
    performance$LogScore, performance$Coverage95, performance$RuntimeSeconds))
  list(performance = performance, prediction = prediction,
       tuning = tuning$selected)
}

started_all <- Sys.time()
results <- lapply(cfg$signals, run_scenario, cfg = cfg)
performance <- do.call(rbind, lapply(results, `[[`, "performance"))
prediction <- do.call(rbind, lapply(results, `[[`, "prediction"))
tuning <- do.call(rbind, Map(function(result, signal) {
  transform(result$tuning, signal = signal)
}, results, cfg$signals))

write.csv(performance, file.path(output_dir, "sa_pgss_benchmark_performance.csv"),
          row.names = FALSE)
write.csv(prediction, file.path(output_dir, "sa_pgss_test_predictions.csv"),
          row.names = FALSE)
write.csv(tuning, file.path(output_dir, "sa_pgss_selected_hyperparameters.csv"),
          row.names = FALSE)
write.csv(performance, file.path(table_dir, "sa_pgss_benchmark_performance.csv"),
          row.names = FALSE)

manifest <- c(
  "Model: state-augmented Poisson-gamma state-space model (sa-PGSS).",
  "Status: paper-based independent reimplementation; no author code was available.",
  "Reference: Irie, Glynn and Aktekin (2022), doi:10.1214/21-AOAS1505.",
  "Observation model: Poisson with a Gamma-Beta multiplicative state evolution.",
  "Discount state: stationary AR(1) on the logit scale.",
  "Inference: bootstrap particle filter, independently for each directed edge.",
  sprintf("Tuning particles: %d; final particles: %d.",
          cfg$tuning_particles, cfg$final_particles),
  "Hyperparameter selection: edge-specific validation log predictive density, times 1201:1500.",
  "Reported test: rolling one-step-ahead, times 1501:1800; each observation is scored before updating.",
  sprintf("Total elapsed seconds: %.1f.",
          as.numeric(difftime(Sys.time(), started_all, units = "secs"))))
writeLines(manifest, file.path(output_dir, "README.txt"))
saveRDS(list(config = cfg, results = results),
        file.path(output_dir, "sa_pgss_benchmark_results.rds"))

message("\nFinal sa-PGSS benchmark performance")
print(performance, row.names = FALSE, digits = 4)
message("Output: ", normalizePath(output_dir))
