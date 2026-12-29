# One matched panel, four chains per seed and one sampler comparison arm.
# Use --chains=2 for the historical pilot or --cores=1 to run serially.
# Rscript --vanilla GLS-paper/tools/adaptive-pilot.R --panel=s4-common-001 \
#   --sampler=centered --seed=662000 --out=results/s4-common-001/centered
# Study 1 uses s1-{correct,displaced}-00{1,2,3}; Study 3 uses
# s3-local-{off,on}-transmit-{off,on}; Study 4 uses s4-{common,partial}-001.
# Use --chains=2 --runs=6 to reproduce the original 12-chain diagnostics.
# The optional --keep argument changes the retained draws per chain (default 80).
# For a quick workflow check use --keep=8. Warmup always lasts 80 sweeps.
suppressPackageStartupMessages(library(bdynets))

pilot_panel <- function(key, experiments) {
  if (grepl("^s4-(common|partial)-001$", key)) {
    # The publication generator uses independent L'Ecuyer streams. Restore
    # the standard generator before the independently seeded MCMC chains.
    original <- RNGkind()
    on.exit(do.call(RNGkind, as.list(original)))
    root <- file.path(experiments, "04-sign-reversal")
    source(file.path(root, "publication", "design.R"), local = TRUE)
    roster <- s4p_roster("unused")
    design <- if (key == "s4-common-001") "common" else "mixed"
    row <- roster[roster$design == design & roster$rho == .25 & roster$replicate == 1L, ]
    z <- s4p_panel(row, s4p_streams(), file.path(root, "reference", "pilot-001"))
    p <- z$data.rds
    p$active <- z$truth.rds$A_pre != 0
    p$flip <- z$truth.rds$A_pre * z$truth.rds$A_post < 0
    p$seed <- 662000L
  } else {
    # Study 1's full T=50 generator is registered by workflow.R.
    for (f in c("designs.R", "methods.R", "workflow.R"))
      source(file.path(experiments, f), local = TRUE)
    if (grepl("^s1-(correct|displaced)-00[123]$", key)) {
      id <- as.integer(sub("^.*-", "", key))
      scenario <- if (startsWith(key, "s1-correct")) "T50-error0" else "T50-error25"
      study <- "01-graph-error"
      seed <- experiment_panel_seed(study, "full", id, 200426L)
      p <- experiment_catalog[[study]]$generator(scenario, "full", seed)
      pairs <- gls_all_pairs(p$graph)
      scores <- matrix(NA_real_, ncol(p$Y), ncol(p$Y))
      scores[cbind(pairs$target, pairs$source)] <- log(pairs$affinity)
      stopifnot(all(is.finite(scores)))
      p$scores <- scores
      p$active <- p$true_A != 0
      p$seed <- 632000L + 100L * id
    } else if (grepl("^s3-local-(off|on)-transmit-(off|on)$", key)) {
      study <- "03-surges"
      seed <- experiment_panel_seed(study, "full", 1L, 200425L)
      p <- experiment_catalog[[study]]$generator(sub("^s3-", "", key), "full", seed)
      p$event <- p$windows$first[p$split$test, , drop = FALSE]
      stopifnot(sum(p$event) == 40L)
      p$seed <- 652000L
    } else stop("Unknown panel. See the panel names at the top of adaptive-pilot.R.")
  }
  p$Y <- rbind(tail(p$pre_history, 1L), p$Y)
  p$train <- p$split$train + 1L
  p$test <- p$split$test + 1L
  stopifnot(identical(c(p$train, p$split$validation + 1L, p$test), 2:nrow(p$Y)))
  p
}

pilot_metrics <- function(p, fit, pred) {
  obs <- p$Y[p$test, , drop = FALSE]
  e <- pred$mean - obs
  total <- t(apply(apply(pred$y, c(1, 3), sum), 1L, sort))
  m <- ncol(total)
  y <- rowSums(obs)
  lower <- total[, ceiling(.025 * m)]
  upper <- total[, ceiling(.975 * m)]
  stopifnot(all(is.finite(e)), all(is.finite(total)))
  result <- data.frame(mae = mean(abs(e)), rmse = sqrt(mean(e^2)),
    total_mae = mean(abs(rowSums(e))), total_coverage = mean(lower <= y & y <= upper),
    total_crps = mean(rowMeans(abs(total - y)) -
      drop(total %*% (2 * seq_len(m) - m - 1)) / m^2),
    event_mae = NA_real_, top20 = NA_integer_, true_flips = NA_integer_, false_flips = NA_integer_)
  # The event masks, true links and reversal times enter only after forecasting.
  if (!is.null(p$event)) {
    result$event_mae <- mean(abs(e[p$event]))
  } else {
    ij <- as.matrix(fit$pairs[c("target", "source")])
    cross <- ij[, 1] != ij[, 2]
    active <- p$active[ij] & cross
    if (is.null(p$flip)) {
      strength <- sqrt(colMeans(fit$amplitude^2))
      result$top20 <- sum(active[cross][order(-strength[cross])[1:20]])
    } else {
      collect <- function(name) do.call(rbind, lapply(fit$chains, "[[", name))
      B <- collect("b")[, rep(c(FALSE, rep(TRUE, ncol(obs))), ncol(obs))]
      L <- collect("ell")
      beta <- collect("beta")[, -1L] # exclude beta_0
      half <- seq_len(ncol(beta) %/% 2L)
      slope <- function(cols) colMeans(B + L * rowMeans(beta[, cols]))
      selected <- slope(half) * slope(-half) < 0
      result$true_flips <- sum(selected & active & p$flip[ij])
      result$false_flips <- sum(selected & active & !p$flip[ij])
    }
  }
  result
}

pilot_run <- function(args, experiments) {
  keys <- sub("^--([^=]+)=.*$", "\\1", args)
  if (!all(grepl("^--(panel|sampler|seed|out|keep|runs|chains|cores)=.+$", args)) || anyDuplicated(keys) ||
      !all(c("panel", "sampler", "out") %in% keys))
    stop("Use --panel=KEY --sampler=original|centered --out=DIR [--seed=N] [--keep=N] [--runs=N] [--chains=N] [--cores=N].")
  opt <- as.list(setNames(sub("^--[^=]+=", "", args), keys))
  if (!opt$sampler %in% c("original", "centered")) stop("Choose original or centered.")
  chains <- if (is.null(opt$chains)) 4L else as.numeric(opt$chains)
  cores <- if (is.null(opt$cores)) NULL else as.numeric(opt$cores)
  runs <- if (is.null(opt$runs)) 1L else as.numeric(opt$runs)
  if (!is.finite(runs) || runs < 1 || runs != floor(runs) || runs > 10000)
    stop("Supply a positive integer number of runs up to 10000.")
  files <- file.path(opt$out, c("metrics.csv", "diagnostics.csv", "pooled-diagnostics.csv"))
  if (any(file.exists(files))) stop("Choose an output directory without previous pilot results.")
  if (!dir.exists(opt$out) && !dir.create(opt$out, recursive = TRUE)) stop("Cannot create output directory.")
  p <- pilot_panel(opt$panel, experiments)
  seed <- if (is.null(opt$seed)) p$seed else as.numeric(opt$seed)
  keep <- if (is.null(opt$keep)) 80L else as.numeric(opt$keep)
  centered <- opt$sampler == "centered"
  results <- diagnostics <- traces <- vector("list", runs)
  for (i in seq_len(runs)) {
    current <- seed + (i - 1L) * 100000
    cfg <- gls_adaptive_control(n_chains = chains, seed = current, n_iter = 80L + keep,
      burn_mcmc = 80L, likelihood = "poisson", interweave = centered,
      center_sweeps = if (centered) 30L else 0L,
      discount_grid = if (startsWith(opt$panel, "s1")) (90:99)/100 else c(.90, .95, .98, .995))
    fit <- gls_fit_adaptive(p$Y, p$graph, train_rows = p$train, graph_scores = p$scores,
                            control = cfg, max_workers = cores)
    # predict() assimilates intervening validation responses before the test rows.
    pred <- predict(fit, rows = p$test, seed = current)
    run <- data.frame(panel = opt$panel, sampler = opt$sampler, seed = current, keep = keep,
                      chains = chains, workers = fit$max_workers,
                      bdynets = as.character(packageVersion("bdynets")))
    results[[i]] <- cbind(run, pilot_metrics(p, fit, pred))
    diagnostics[[i]] <- data.frame(run, gls_diagnostics(fit), row.names = NULL)
    traces[[i]] <- lapply(fit$chains, function(chain) list(pars = chain$pars))
  }
  metrics <- do.call(rbind, results)
  diagnostics <- do.call(rbind, diagnostics)
  if (runs > 1L) {
    # Combine chains, never average per-run Rhats. Each column represents
    # a different chain on the very same counts, map and sampler.
    fit$chains <- do.call(c, traces)
    fit$control$n_chains <- length(fit$chains)
    pooled <- data.frame(panel = opt$panel, sampler = opt$sampler, chains = length(fit$chains),
                         gls_diagnostics(fit), row.names = NULL)
    write.csv(pooled, files[3L], row.names = FALSE)
  }
  write.csv(metrics, files[1L], row.names = FALSE)
  write.csv(diagnostics, files[2L], row.names = FALSE)
  print(metrics)
}

if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  experiments <- file.path(dirname(dirname(normalizePath(script))), "experiments")
  pilot_run(commandArgs(TRUE), experiments)
}
