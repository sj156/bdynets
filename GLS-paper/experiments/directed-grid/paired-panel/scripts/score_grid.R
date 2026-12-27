# Score experiment 2 on one matched panel: Rscript score_grid.R input.rds fit.rds score.rds
grid_score_fit <- function(input, stored_fit, here, criterion = c("mean_neg_log_prob", "poisson_deviance")) {
  criterion <- match.arg(criterion)
  tools_env <- new.env(parent = globalenv())
  source_local <- function(p) sys.source(p, envir = tools_env)
  source_local(file.path(here, "..", "..", "..", "study2", "metrics.R"))
  source_local(file.path(here, "grid_recovery.R"))
  source_local(file.path(here, "grid_forecast.R"))
  source_local(file.path(here, "select_dss.R"))
  study <- asNamespace("bdynets")
  tr <- input$split$train; va <- input$split$validation; te <- input$split$test
  stopifnot(identical(as.integer(unlist(input$split)), seq_len(nrow(input$Y))),
    identical(stored_fit$pairs[c("target","source")], input$pairs[c("target","source")]),
    identical(dim(input$truth_lambda), dim(input$Y)),
    identical(dim(input$truth_theta), c(nrow(input$pairs), nrow(input$Y))))
  method <- stored_fit$method
  ytest <- input$Y[te,,drop=FALSE]
  observations <- input$Y[va,,drop=FALSE]
  if (identical(method, "lasso")) {
    fit <- stored_fit
    stopifnot(identical(fit$test_rows, te), identical(dim(fit$mu_test), dim(ytest)),
              length(fit$coefficients) == nrow(input$pairs),
              identical(fit$selection, fit$coefficients != 0))
    path_table <- fit$test_path
    path_table$validation_loss <- path_table$validation_deviance
    path_table$criterion <- "poisson_deviance"
    path_table$primary <- path_table$selected
    path_table$sensitivity <- path_table$continuous <- FALSE
    scales <- list(validation_min = rep(1, nrow(input$pairs)))
    selections <- list(validation_min = fit$selection)
    predictions <- list(validation_min = bdynets::poisson_count_forecast(ytest, fit$mu_test))
    extra <- list()
  } else {
    fit <- bdynets::gls_load_draws(stored_fit)
    cfg <- fit$control
    if (startsWith(method,"adaptive_")) {
      stopifnot(identical(cfg$baseline_pooling,"adaptive"))
      ids <- unique(round(seq(1L,dim(fit$gamma)[1L],length.out=min(100L,dim(fit$gamma)[1L]))))
      for (j in seq_len(dim(fit$gamma)[3L]))
        if (ncol(fit$baseline_global_scale)!=1L+dim(fit$gamma)[3L] ||
            !any(fit$gamma[ids,,j] != fit$gamma[ids,1L,j])) stop("Expected hierarchical calendar slopes.")
    }
    stopifnot(identical(input$Y, fit$Y), identical(input$covariates,fit$covariates),
              identical(input$split, fit$split), identical(cfg$dss_predictive_tolerance, 0.007))
    seed <- function(label) bdynets::gls_study_seed(label, 0, cfg)
    test_ids <- study$balanced_indices(fit$chain_id, cfg$predictive_draws,
                                       seed("protocol paired test draws"))
    test_seed <- seed("protocol paired test states")
    test_pos <- length(va) + seq_along(te)
    by_chain <- split(seq_along(fit$chain_id), fit$chain_id)
    amplitude <- identical(cfg$selection, "amplitude")
    if (amplitude) {
      # The support is scored separately. All multipliers for prediction stay at one.
      screen <- bdynets::gls_screen(fit)
      path_table <- NULL
      path <- list(D = matrix(1, nrow(fit$pairs), 1L))
      decision <- c(continuous = 1L)
      scales <- list(continuous = path$D[,1L])
      selections <- list(continuous = screen$selected)
      chain_support <- vapply(by_chain, function(ids)
        bdynets::gls_screen(fit$amplitude[ids,,drop=FALSE], cfg$delta_A, cfg$c_A)$selected,
        logical(nrow(fit$pairs)))
    } else {
      message("Building training DSS path")
      path <- study$.gls_study_build_dss_path(fit, fit$X[tr,,drop=FALSE],
        fit$covariates[tr,,drop=FALSE], input$Y[tr,,drop=FALSE], 0, cfg)
      # Use common seeds across the six conditions.
      path_ids <- seq_along(path$size)
      full <- which(path$type == "continuous full")
      stopifnot(length(full) == 1L, all(path$D[,full] == 1))
      validation_ids <- study$balanced_indices(fit$chain_id, cfg$dss_validation_draws,
                                              seed("DSS validation draws"))
      validation_seed <- seed("DSS validation CRN")
      loss <- matrix(NA_real_, length(va), length(path_ids))
      chain_indices <- split(seq_along(validation_ids), fit$chain_id[validation_ids])
      chain_loss <- lapply(chain_indices, function(i) loss)
      predict <- tools_env$grid_predictor(fit, here, tools_env, validation_ids, validation_seed, rows = va)
      message("Evaluating ", length(path_ids), " candidate supports with ", length(validation_ids), " draws")
      for (j in path_ids) {
        lambda <- predict(path$D[,j])
        loss[,j] <- bdynets::gls_dss_validation_loss(observations, lambda, criterion, nb_size=fit$nb_size[validation_ids])
        for (chain in names(chain_indices))
          chain_loss[[chain]][,j] <- bdynets::gls_dss_validation_loss(
            observations, lambda[,,chain_indices[[chain]],drop=FALSE], criterion,
            nb_size=fit$nb_size[validation_ids[chain_indices[[chain]]]])
      }
      select <- function(z) tools_env$select_divvy_dss_path(z, path$size, block = 8L)
      primary <- select(loss)
      eligible <- which(primary$loss <= (1 + cfg$dss_predictive_tolerance) * primary$loss[full])
      tolerance <- eligible[order(path$size[eligible], primary$loss[eligible], eligible)[1L]]
      decision <- c(continuous = full, paired_1se = primary$pick, tolerance_007 = tolerance)
      chain_picks <- vapply(chain_loss, function(z) select(z)$pick, integer(1))
      path_table <- data.frame(candidate = path_ids, size = path$size, penalty = path$penalty,
        type = path$type, criterion = criterion, validation_loss = primary$loss, paired_se = primary$paired_se,
        paired_eligible = primary$eligible, tolerance_eligible = path_ids %in% eligible,
        validation_min = path_ids == primary$best, primary = path_ids == primary$pick,
        sensitivity = path_ids == tolerance, continuous = path_ids == full)
      scales <- lapply(decision, function(j) path$D[,j])
      selections <- lapply(decision, function(j) path$support[,j])
      chain_support <- path$support[,chain_picks,drop=FALSE]
      colnames(chain_support) <- names(chain_picks)
      top <- path$size[primary$pick]
      ranking_support <- vapply(by_chain, function(ids) {
        a <- colMeans(fit$amplitude[ids,,drop=FALSE])
        seq_along(a) %in% head(order(-a, seq_along(a)), top)
      }, logical(nrow(fit$pairs)))
      rm(predict, lambda)
    }
    compare <- function(support, rule) {
      pairs <- combn(colnames(support), 2L)
      data.frame(rule = rule, chain1 = pairs[1L,], chain2 = pairs[2L,],
        jaccard = apply(pairs, 2L, function(ij) {
          a <- support[, ij[1L]]; b <- support[, ij[2L]]
          if (any(a | b)) sum(a & b) / sum(a | b) else NA_real_
        }))
    }
    # Reconstruct the final predictive distribution using balanced draws. The
    # validation segment conditions the filter before the first test prediction.

    predict <- tools_env$grid_predictor(fit, here, tools_env, test_ids, test_seed)
    predictions <- list()
    for (j in unique(decision)) {
      all <- predict(path$D[,j])
      lam <- all[test_pos,,,drop=FALSE]
      predictions[[as.character(j)]] <- bdynets::gls_count_mixture_forecast(lam, ytest, nb_size=fit$nb_size[test_ids], seed = test_seed)
      rm(all, lam)
    }
    predictions <- setNames(predictions[as.character(decision)], names(decision))
    diagnostics <- bdynets::gls_diagnostics(fit)
    diagnostics$signal <- input$signal
    diagnostics$PassRhat <- ifelse(is.finite(diagnostics$SplitRhat),
      diagnostics$SplitRhat <= cfg$mcmc_rhat_threshold, NA)
    diagnostics$PassESS <- ifelse(is.finite(diagnostics$ESS), diagnostics$ESS >= cfg$mcmc_ess_threshold, NA)
    diagnostics$Converged <- diagnostics$PassRhat & diagnostics$PassESS
    chains <- do.call(rbind, lapply(names(by_chain), function(id) {
      ix <- by_chain[[id]]
      data.frame(chain = id, retained = length(ix), network_RMS = mean(fit$network_rms[ix]),
        tau = mean(fit$tau[ix]), selected_pairs = sum(chain_support[, id]))
    }))
    extra <- if (amplitude) list(screen = screen, chain_support = chain_support,
      chain_jaccard = compare(chain_support, "amplitude"), chains = chains,
      diagnostics = diagnostics, control = list(selection = "amplitude",
        test_draws = test_ids, test_seed = test_seed)) else list(validation_time_loss = loss, chain_picks = chain_picks,
      chain_support = chain_support, chain_jaccard = rbind(compare(chain_support, "paired_1se"),
        compare(ranking_support, "amplitude_top_L")), chains = chains, diagnostics = diagnostics,
      control = list(block_length = 8L, tolerance = cfg$dss_predictive_tolerance,
        path_draws = path$draws, validation_draws = validation_ids, test_draws = test_ids,
        validation_seed = validation_seed, test_seed = test_seed))
  }
  scores <- do.call(rbind, lapply(names(predictions), function(name) {
    p <- predictions[[name]]
    data.frame(summary = name, tools_env$s2_forecast_metrics(ytest, p),
      retained_pairs = sum(selections[[name]]))
  }))
  stopifnot(all(is.finite(as.matrix(scores[setdiff(names(scores), c("summary", "mean_neg_log_prob"))]))))
  estimates <- tools_env$grid_training_estimate(fit, length(tr))
  recovery <- tools_env$grid_recovery(input, estimates, scales, selections)
  result <- c(list(scores = scores, path = path_table, predictions = predictions,
    test_rows = te, training_rows = tr, validation_rows = va,
    scales = scales), recovery, extra)
  for (name in names(result)) if (is.data.frame(result[[name]]))
    result[[name]] <- data.frame(case_id = input$case_id, method = method, result[[name]], row.names = NULL)
  result
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  criterion <- if (length(args) == 4L) match.arg(args[4L], c("mean_neg_log_prob", "poisson_deviance")) else "mean_neg_log_prob"
  if (!length(args) %in% 3:4) stop("Rscript score_grid.R <input.rds> <fit.rds> <score.rds>")
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))
  input_md5 <- unname(tools::md5sum(args[1L]))
  fit_md5 <- unname(tools::md5sum(args[2L]))
  stopifnot(!is.na(input_md5), !is.na(fit_md5))
  cached <- file.exists(args[3L])
  if (cached) {
    result <- readRDS(args[3L])
    stopifnot(identical(result$input_md5, input_md5), identical(result$fit_md5, fit_md5))
    cached <- identical(result$forecast_schema, 3L) && identical(result$criterion, criterion)
  }
  if (!cached) {
    stored_fit <- readRDS(args[2L])
    stopifnot(identical(stored_fit$input_md5, input_md5))
    start <- Sys.time()
    result <- grid_score_fit(readRDS(args[1L]), stored_fit, here, criterion)
    result$criterion <- criterion
    result$forecast_schema <- 3L
    result$input_md5 <- input_md5
    result$fit_md5 <- fit_md5
    result$elapsed_seconds <- as.numeric(difftime(Sys.time(), start, units = "secs"))
  }
  for (name in c("scores", "recovery", "pair_recovery", "screen", "path", "chain_jaccard", "chains", "diagnostics"))
    if (!is.null(result[[name]])) write.csv(result[[name]], file.path(dirname(args[3L]),
      paste0(name, ".csv")), row.names = FALSE, na = "")
  if (!cached) {
    tmp <- tempfile(".grid-score-", tmpdir = dirname(args[3L]))
    saveRDS(result, tmp)
    if (!file.rename(tmp, args[3L])) stop("Could not publish score")
  }
  print(result$scores, row.names = FALSE)
}
