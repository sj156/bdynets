#!/usr/bin/env Rscript
# Run from any directory. Data and helpers are relative to this file.
args <- commandArgs(TRUE)
seeds <- c(divvy = 721000L, winter = 722000L, pems = 723000L,
           chicago = 724000L, south = 725000L, small = 726000L)
if (length(args) != 3L || !args[1] %in% c(names(seeds), "all") ||
    !args[2] %in% c("prepare", "smoke", "joint", "long") || !nzchar(args[3]))
  stop("Usage: Rscript --vanilla run.R {divvy|winter|pems|small|south|chicago|all} ",
       "{prepare|smoke|joint|long} OUTPUT_DIRECTORY", call. = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
ap <- normalizePath(file.path(here, "../../applications"), mustWork = TRUE)
source(file.path(here, "inputs.R"))
suppressPackageStartupMessages(library(bdynets))
if (!exists(".agls_joint_layout", asNamespace("bdynets"), inherits = FALSE))
  stop("Install bdynets from this checkout and put its library first in R_LIBS.")
workers <- as.integer(Sys.getenv("WORKERS", "4"))
stopifnot(!is.na(workers), workers > 0L)
dir.create(file.path(args[3], "inputs"), recursive = TRUE, showWarnings = FALSE)
root <- normalizePath(args[3], mustWork = TRUE)
package_files <- c(system.file("R/bdynets.rdb", package = "bdynets", mustWork = TRUE),
                   getLoadedDLLs()[["bdynets"]][["path"]])
save_rds <- function(x, path) {
  bdynets_atomic_write(path, function(tmp) saveRDS(x, tmp, compress = FALSE))
}

run_panel <- function(app, mode) {
  d <- pilot_input(app, ap)
  input <- file.path(root, "inputs", paste0(app, ".rds"))
  if (!file.exists(input)) bdynets_atomic_write(input, function(tmp) saveRDS(d, tmp))
  if (!identical(d, readRDS(input))) stop("Existing input differs from checkout: ", input)
  message(app, "  ", ncol(d$Y), " series, ", nrow(d$pairs), " terms, ",
          sum(d$mask), " scored cells. Lag checksum verified.")
  if (mode == "prepare") return(invisible(NULL))
  out <- file.path(root, "results", paste(app, mode, sep = "-"))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  seed <- seeds[[app]]
  forecast_seed <- seed + 20000L
  iters <- switch(mode, smoke = 8L, joint = 400L, long = 1600L)
  cfg <- gls_adaptive_control(n_chains = 4L, n_iter = iters, burn_mcmc = iters %/% 2L,
    thin = max(1L, iters %/% 200L), likelihood = "nb", seed = seed, expanded = TRUE,
    progress_every = 100L)
  manifest <- list(input = tools::md5sum(input), control = cfg, forecast_seed = forecast_seed,
                   package = tools::md5sum(package_files), R = R.version.string)
  meta <- file.path(out, "manifest.rds")
  if (!file.exists(meta)) save_rds(manifest, meta)
  if (!identical(manifest, readRDS(meta))) stop("Run settings changed. Use a fresh output directory.")
  result <- file.path(out, "prediction.rds")
  if (file.exists(result)) {
    stopifnot(identical(readRDS(result)$manifest, manifest))
    message("Already complete: ", out)
    return(invisible(NULL))
  }

  start <- proc.time()[3]
  ck <- file.path(out, "chains")
  fit <- gls_fit_adaptive(d$Y, d$graph, d$Q, d$tr, pairs = d$pairs,
    lag_counts = d$lag_counts, history = d$history, control = cfg, max_workers = workers,
    checkpoint_dir = ck, checkpoint_every = 100L, resume = dir.exists(ck))
  fit_sec <- unname(proc.time()[3] - start)
  save_rds(fit, file.path(out, "fit.rds"))
  dg <- gls_diagnostics(fit)
  write.csv(dg, file.path(out, "diagnostics.csv"), row.names = FALSE)

  # Preserve chain-level conditional means and global posterior draw order.
  start <- proc.time()[3]
  count <- (cfg$n_iter - cfg$burn_mcmc) %/% cfg$thin
  draws <- seq_len(cfg$n_chains * count)
  ids <- split(draws, rep(seq_len(cfg$n_chains), each = count))
  parts <- parallel::mclapply(ids, function(ix)
    predict(fit, rows = d$te, draws = ix, seed = forecast_seed, max_workers = 1L),
    mc.cores = fit$max_workers, mc.set.seed = FALSE)
  stopifnot(all(vapply(parts, inherits, logical(1), "gls_adaptive_prediction")))
  n <- length(d$te)
  k <- ncol(d$Y)
  pr <- parts[[1]]
  pr$draws <- draws
  cm <- sapply(parts, function(x) as.vector(x$mean))
  pr$mean <- matrix(rowMeans(cm), n, k)
  for (field in c("lambda", "y"))
    pr[[field]] <- array(unlist(lapply(parts, "[[", field), use.names = FALSE), c(n, k, length(draws)))
  pr$nb_size <- unlist(lapply(parts, "[[", "nb_size"), use.names = FALSE)
  forecast_sec <- unname(proc.time()[3] - start)
  stopifnot(all(is.finite(pr$y)), all(is.finite(cm)), identical(manifest$input, tools::md5sum(input)))

  scores <- gls_forecast_summary(pr, d$Y, level = .95)[c(d$mask), ]
  stopifnot(nrow(scores) == sum(d$mask), all(is.finite(scores$log_score)))
  error <- scores$mean_intensity - scores$observed
  summary <- data.frame(panel = app, mode = mode, cells = nrow(scores),
    mae = mean(abs(error)), rmse = sqrt(mean(error^2)), nlpd = -mean(scores$log_score),
    coverage95 = mean(scores$count_lower <= scores$observed & scores$observed <= scores$count_upper),
    width95 = mean(scores$count_upper - scores$count_lower))
  write.csv(summary, file.path(out, "scores.csv"), row.names = FALSE)
  save_rds(list(pred = pr, chain_mean = cm, diagnostics = dg, control = cfg, fit_sec = fit_sec,
                forecast_sec = forecast_sec, seed = seed, forecast_seed = forecast_seed,
                manifest = manifest), result)
  print(summary, row.names = FALSE)
}

for (app in if (args[1] == "all") names(seeds) else args[1]) run_panel(app, args[2])
