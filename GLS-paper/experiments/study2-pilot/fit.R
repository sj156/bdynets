# Reuse the paired-grid likelihood, static sampler, rank-one accelerator,
# and rolling DSS scorer. All six arms get the same baseline and dictionary.
pilot_models <- data.frame(
  model = paste0("M", 1:6),
  graph = rep(c(FALSE, TRUE), 3L),
  scales = rep(c("static", "independent", "shared"), each = 2L)
)
pilot_cases <- c("static", "complete", "partial", "disjoint")

pilot_features <- function(input, graph) {
  feature <- getFromNamespace(".gls_study_make_graph_laplace_feature", "bdynets")
  f <- feature(input$graph, input$pairs, 0.9)[, 1L]
  cross <- input$pairs$source != input$pairs$target
  # Preserve the diagonal scores, cross-link mean and chi prior exactly.
  # Re-standardizing here would change the self-lag prior.
  if (!graph) f[cross] <- mean(f[cross])
  matrix(f, ncol = 1L, dimnames = list(NULL, if (graph) "graph_laplace" else "self_vs_cross"))
}

pilot_control <- function(profile, replicate, case_id, model) {
  spec <- pilot_models[match(model, pilot_models$model), ]
  stopifnot(profile %in% c("smoke", "pilot"), replicate %in% 1:10,
            case_id %in% pilot_cases, !is.na(spec$model))
  smoke <- profile == "smoke"
  # Distinct chain streams across fits. Data seeds are separate and paired.
  seed <- 220000000L + 100000L * replicate + 10000L * match(case_id, pilot_cases) +
    1000L * match(model, pilot_models$model)
  bdynets::gls_study_control("full", backend="cpp", selection=bdynets:::.gls_launcher_selection(), nb_size_prior=bdynets:::.gls_launcher_prior(), dss_weight="fisher",
    seed = seed, signal_grid = 0.15,
    n_total = 1800L, train_fraction = .4, validation_fraction = .1,
    local_scale_mode = if (spec$scales == "independent") "independent" else "shared",
    n_chains = 4L, n_iter = if (smoke) 24L else 15000L,
    burn_mcmc = if (smoke) 12L else 5000L, thin = 1L,
    dss_n_lambda = if (smoke) 6L else 100L,
    dss_max_draws = if (smoke) 12L else 600L,
    dss_validation_draws = if (smoke) 8L else 150L,
    predictive_draws = if (smoke) 12L else 600L,
    dss_predictive_tolerance = 0.007)
}

pilot_chain <- function(chain, args, adapter, libraries) {
  .libPaths(libraries)
  env <- new.env(parent = globalenv())
  sys.source(adapter, env)
  do.call(env$grid_study_chain_kernel(), c(args, list(chain_id = chain)))
}

pilot_fit <- function(input, model, profile, scripts, directory, identity, cores, every, min_free = 1L) {
  spec <- pilot_models[match(model, pilot_models$model), ]
  static <- spec$scales == "static"
  cfg <- pilot_control(profile, input$metadata$replicate, input$case_id, model)
  tr <- input$split$train
  raw <- log1p(rbind(input$pre_history, head(input$Y, -1L)))
  ns <- asNamespace("bdynets")
  std <- ns$.gls_study_standardize_from_train(raw, tr)
  features <- pilot_features(input, spec$graph)
  store <- ns$.gls_checkpoint_store(directory, NULL, min(100L, every), every,
    file.exists(file.path(directory, "run.rds")),
    list(engine = "study2-pilot", control = cfg, identity = identity, features = features))
  store$checkpoint_guard <- pilot_guard
  store$min_free_gib <- min_free
  # Only the training observations and the complete, unlabelled pair dictionary
  # enter the sampler. No truth labels, validation or test responses are sent.
  y <- input$Y[tr, , drop = FALSE]
  args <- list(Y = y, X = std$X[tr, , drop = FALSE], Q = input$covariates[tr, , drop = FALSE],
    pairs = input$pairs, Fg = features, means = pmax(colMeans(y), 0.5 / length(tr)),
    signal = input$signal, cfg = cfg, draw_store = store)
  adapter <- file.path(scripts, if (static) "grid_static_kernel.R" else "study_rank_one.R")
  ids <- seq_len(cfg$n_chains)
  if (cores > 1L) {
    workers <- parallel::makePSOCKcluster(min(cores, length(ids)),
      outfile = file.path(dirname(directory), "chains.log"))
    on.exit(parallel::stopCluster(workers))
    chains <- parallel::parLapply(workers, ids, pilot_chain, args, adapter, .libPaths())
  } else {
    chains <- lapply(ids, pilot_chain, args, adapter, .libPaths())
  }
  ns$.gls_check_chains(chains, ids)
  # Keep one copy of the arrays for diagnostics, instead of also retaining
  # four full chain objects. The chunk reader checks every hash and range.
  draws <- ns$.gls_read_disk_draws(chains, store$path, cfg,
    seq_len(cfg$n_chains * ((cfg$n_iter - cfg$burn_mcmc) %/% cfg$thin)))
  counts <- vapply(chains, function(ch) ch$draw_chunks$n_saved, integer(1))
  fit <- c(list(label = "GLS", method = if (static) "static_physical" else "dynamic_physical",
    pilot_model = model, signal = input$signal, pairs = input$pairs, Fg = features, chains = chains,
    chain_id = rep(ids, counts), control = cfg, Y = input$Y, X = std$X, covariates = input$covariates,
    split = input$split, train_rows = tr, graph = input$graph, r_nb_t = chains[[1L]]$r_nb_t,
    initial_theta_bar = chains[[1L]]$initial_theta_bar), draws)
  class(fit) <- "gls_study_fit"
  fit
}

pilot_score <- function(input, fit, scripts) {
  env <- new.env(parent = globalenv())
  sys.source(file.path(scripts, "score_grid.R"), env)
  score <- env$grid_score_fit(input, fit, scripts)
  out <- pilot_metrics(input, fit, score)
  diag <- score$diagnostics
  if (fit$method == "dynamic_physical") {
    # Monitor identifiable temporal variation separately from overall RMS.
    b <- fit$beta_path[, -1L, 1L]
    rms <- sqrt(rowMeans((b - rowMeans(b))^2))
    cross <- which(fit$pairs$source != fit$pairs$target)
    rank_stats <- getFromNamespace(".gls_rank_diagnostics", "bdynets")
    stats <- vapply(cross, function(j)
      rank_stats(matrix(abs(fit$L[, j, 1L]) * rms, ncol = fit$control$n_chains)), numeric(3))
    extra <- diag[rep(1L, length(cross)), ]
    extra$ParameterType <- "centered_RMS"
    extra$Parameter <- fit$pairs$pair[cross]
    extra$SplitRhat <- stats[1L, ]
    extra$ESS <- stats[2L, ]
    extra$TailESS <- stats[3L, ]
    extra$PassRhat <- is.finite(extra$SplitRhat) & extra$SplitRhat <= fit$control$mcmc_rhat_threshold
    extra$PassESS <- is.finite(extra$ESS) & extra$ESS >= fit$control$mcmc_ess_threshold
    extra$Converged <- extra$PassRhat & extra$PassESS
    diag <- rbind(diag, extra)
    score$diagnostics <- diag
  }
  out$metrics$diagnostic_failures <- sum(!diag$Converged | is.na(diag$Converged))
  out$metrics$min_bulk_ESS <- min(diag$ESS)
  out$metrics$max_Rhat <- max(diag$SplitRhat)
  out$metrics$network_Rhat <- diag$SplitRhat[diag$ParameterType == "network_RMS"]
  out$metrics$network_ESS <- diag$ESS[diag$ParameterType == "network_RMS"]
  out$metrics$elapsed_seconds <- sum(vapply(fit$chains, function(x) x$elapsed, numeric(1)))
  out$metrics$network_ESS_per_second <- out$metrics$network_ESS / out$metrics$elapsed_seconds
  for (name in c("chains", "diagnostics", "chain_jaccard", "screen", "path", "chain_picks", "control"))
    out[[name]] <- score[[name]]
  out$acceptance <- lapply(fit$chains, function(x) x[grep("acceptance|elapsed", names(x))])
  out$forecast <- lapply(score$predictions[intersect(c("continuous", "paired_1se"), names(score$predictions))],
    function(p) p[intersect(names(p), c("mean", "lower", "upper"))])
  out
}
