# Panel-level scores for a loaded Gaussian shrinkage fit and its grid_score_fit
# output. All link metrics exclude self-lags. Truth is used only for evaluation.

# Area under the precision-recall step function (average precision). Include
# all tied scores together, so a constant ranking gets the event prevalence.
# A one-class population cannot assess discrimination.
pilot_average_precision <- function(truth, score) {
  stopifnot(is.logical(truth), !anyNA(truth), length(truth) == length(score),
            all(is.finite(score)))
  if (!any(truth) || all(truth)) return(NA_real_)
  ix <- order(score, decreasing = TRUE)
  ends <- which(!duplicated(score[ix], fromLast = TRUE))
  tp <- cumsum(truth[ix])[ends]
  sum(diff(c(0, tp)) * (tp / ends)) / sum(truth)
}

# Deterministic midpoints of equal-sized strata within each chain. Cap the
# draw budget across chains and take equal numbers from unequal chain lengths.
pilot_interval_ids <- function(chain, budget = 2000L) {
  stopifnot(length(chain) > 0L, !anyNA(chain))
  groups <- split(seq_along(chain), chain, drop = TRUE)
  per <- min(min(lengths(groups)), budget %/% length(groups))
  stopifnot(per >= 1L)
  unlist(lapply(groups, function(ix) {
    ix[1L + floor((seq_len(per) - 0.5) * length(ix) / per)]
  }), use.names = FALSE)
}

# Equal-tailed pointwise intervals for theta_bar + L * beta(t). Exclude the
# time-zero state. Keep the same draws for each part of a trajectory, preserving
# their joint posterior and invariance to simultaneous factor/loading sign flips.
# Work on one link and a block of times at a time, never a draws x pairs x time
# array. For the rank-zero fit, the same interval applies at every training time.
pilot_coefficient_intervals <- function(fit, truth, index, ids) {
  dynamic <- fit$method == "dynamic_physical"
  nt <- ncol(truth)
  blocks <- split(seq_len(nt), (seq_len(nt) - 1L) %/% 64L)
  if (dynamic) {
    beta <- matrix(fit$beta_path[ids, -1L, 1L], nrow = length(ids), ncol = nt)
  }
  bounds <- function(x) stats::quantile(x, c(.025, .975), names = FALSE, type = 7)
  intervals <- matrix(NA_real_, nrow(truth), 2L,
                      dimnames = list(NULL, c("coverage", "width")))
  for (p in index) {
    base <- fit$theta_bar[ids, p]
    if (dynamic) {
      loading <- fit$L[ids, p, 1L]
      ci <- matrix(NA_real_, 2L, nt)
      for (j in blocks) {
        draws <- base + loading * beta[, j, drop = FALSE]
        ci[, j] <- apply(draws, 2L, bounds)
      }
    } else {
      ci <- matrix(bounds(base), nrow = 2L)
    }
    intervals[p, ] <- c(mean(ci[1L, ] <= truth[p, ] & truth[p, ] <= ci[2L, ]),
                         mean(ci[2L, ] - ci[1L, ]))
  }
  intervals
}

pilot_metrics <- function(input, fit, score) {
  tr <- input$split$train
  te <- input$split$test
  pairs <- input$pairs
  kind <- input$truth_type
  n <- nrow(pairs)
  s <- length(fit$chain_id)
  stopifnot(fit$method %in% c("dynamic_physical", "static_physical"),
            identical(fit$pairs[c("source", "target")], pairs[c("source", "target")]),
            identical(score$training_rows, tr), identical(score$test_rows, te),
            all(score$scores$method == fit$method), all(score$scores$case_id == input$case_id),
            identical(dim(fit$theta_bar), c(s, n)),
            length(kind) == n, all(kind %in% c("self", "inactive", "persistent", "dynamic", "both")),
            all((kind == "self") == (pairs$source == pairs$target)),
            identical(dim(input$truth_theta), c(n, nrow(input$Y))),
            identical(dim(input$truth_lambda), dim(input$Y)))
  if (fit$method == "dynamic_physical") {
    stopifnot(identical(dim(fit$L), c(s, n, 1L)),
              identical(dim(fit$beta_path), c(s, length(tr) + 1L, 1L)))
  }

  # Decompose the posterior mean *total* path into its training average and
  # centered part, identifiable even if the factor shifts or changes sign.
  truth <- input$truth_theta[, tr, drop = FALSE]
  estimate <- score$training_mean_trajectory
  stopifnot(identical(dim(estimate), dim(truth)), length(score$training_amplitude) == n,
            all(is.finite(truth)), all(is.finite(estimate)))
  mean_error <- rowMeans(estimate) - rowMeans(truth)
  est_centered <- estimate - rowMeans(estimate)
  true_centered <- truth - rowMeans(truth)
  cross <- which(kind != "self")
  active <- which(kind %in% c("persistent", "dynamic", "both"))
  dynamic <- which(kind %in% c("dynamic", "both"))
  persistent <- which(kind %in% c("persistent", "both"))
  static <- which(kind == "persistent")
  null <- which(kind == "inactive")
  stopifnot(length(active) > 0L, length(null) > 0L,
            all(truth[null, ] == 0), all(rowMeans(truth[active, , drop = FALSE]^2) > 0))
  ids <- pilot_interval_ids(fit$chain_id)
  ci <- pilot_coefficient_intervals(fit, truth, active, ids)

  # Score the configured structural decision by its support flag,
  # keeping it separate from all posterior rankings and coefficient estimates.
  amplitude <- !is.null(score$screen)
  dss <- subset(score$pair_recovery, summary == (if (amplitude) "continuous" else "paired_1se"))
  stopifnot(nrow(dss) == n, all(dss$target == pairs$target), all(dss$source == pairs$source),
            !anyNA(dss$selected), all(dss$selected %in% c(0, 1)))
  selected <- as.logical(dss$selected)
  tp <- sum(selected[active])
  fp <- sum(selected[null])
  fn <- length(active) - tp

  # Total activity ranks by posterior mean of training RMS. Component scores
  # use the absolute time average and centered RMS of the posterior mean path.
  # Store every candidate cross-link for later PR curves, even if omitted by DSS.
  links <- data.frame(
    source = pairs$source, target = pairs$target, truth_type = kind,
    active = seq_len(n) %in% active, persistent = seq_len(n) %in% persistent,
    dynamic = seq_len(n) %in% dynamic, active_score = score$training_amplitude,
    persistent_score = abs(rowMeans(estimate)), dynamic_score = sqrt(rowMeans(est_centered^2)),
    dss_selected = selected, trajectory_RMSE = sqrt(rowMeans((estimate - truth)^2)),
    mean_error = mean_error, centered_RMSE = sqrt(rowMeans((est_centered - true_centered)^2)),
    coefficient_coverage95 = ci[, "coverage"], coefficient_width95 = ci[, "width"])
  links <- links[cross, , drop = FALSE]
  rownames(links) <- NULL

  # Separate posterior screens for total and time-varying effects. For a
  # rank-one draw, centered RMS is |L| times the centered RMS of beta.
  # Use the same 0.01 effect cutoff as the manuscript amplitude screen.
  cutoff <- if (amplitude) score$screen$delta_A[1] else 0.01
  links$active_probability <- vapply(cross, function(j)
    mean(fit$amplitude[, j] > cutoff), numeric(1))
  if (fit$method == "dynamic_physical") {
    beta <- fit$beta_path[, -1L, 1L]
    beta_rms <- sqrt(rowMeans((beta - rowMeans(beta))^2))
    links$dynamic_probability <- vapply(cross, function(j)
      mean(abs(fit$L[, j, 1L]) * beta_rms > cutoff), numeric(1))
  } else links$dynamic_probability <- 0
  screen <- function(truth, prob, prefix) {
    pick <- prob > (if (amplitude) score$screen$c_A[1] else .5)
    hits <- sum(truth & pick)
    denom <- sum(pick) + sum(truth)
    v <- data.frame(selected = sum(pick), FP = sum(!truth & pick),
      precision = if (any(pick)) hits / sum(pick) else NA_real_,
      recall = if (any(truth)) hits / sum(truth) else NA_real_,
      F1 = if (denom) 2 * hits / denom else NA_real_)
    names(v) <- paste0(prefix, names(v))
    v
  }

  # Co-movement is the signed time covariance (denominator T) between two
  # centered trajectories. RMSE uses every unordered pair of active cross-links,
  # including spurious movement on constant links. Sign accuracy uses only
  # truly varying pairs, with zero estimated covariance scored as a miss.
  covariance <- function(paths, ix) {
    z <- tcrossprod(paths[ix, , drop = FALSE]) / length(tr)
    z[lower.tri(z)]
  }
  rmse <- function(x) if (length(x)) sqrt(mean(x^2)) else NA_real_
  active_error <- covariance(est_centered, active) - covariance(true_centered, active)
  true_cov <- covariance(true_centered, dynamic)
  estimated_cov <- covariance(est_centered, dynamic)
  genuine <- true_cov != 0
  a <- links$active
  metrics <- data.frame(
    active_AP = pilot_average_precision(a, links$active_score),
    persistent_AP = pilot_average_precision(links$persistent, links$persistent_score),
    dynamic_AP = pilot_average_precision(links$dynamic, links$dynamic_score),
    persistent_active_AP = pilot_average_precision(links$persistent[a], links$persistent_score[a]),
    dynamic_active_AP = pilot_average_precision(links$dynamic[a], links$dynamic_score[a]),
    false_variation_static = rmse(est_centered[static, , drop = FALSE]),
    trajectory_RMSE_active = rmse((estimate - truth)[active, , drop = FALSE]),
    trajectory_RMSE_inactive = rmse((estimate - truth)[null, , drop = FALSE]),
    mean_RMSE_active = rmse(mean_error[active]),
    centered_RMSE_active = rmse((est_centered - true_centered)[active, , drop = FALSE]),
    centered_RMSE_dynamic = rmse((est_centered - true_centered)[dynamic, , drop = FALSE]),
    comovement_RMSE = rmse(active_error),
    comovement_sign_accuracy = if (any(genuine))
      mean(sign(estimated_cov[genuine]) == sign(true_cov[genuine])) else NA_real_,
    coefficient_coverage95_active = mean(ci[active, "coverage"]),
    coefficient_width95_active = mean(ci[active, "width"]),
    coefficient_draws = length(ids),
    dss_selected = tp + fp, dss_TP = tp, dss_FP = fp, dss_FN = fn,
    dss_precision = if (tp + fp > 0L) tp / (tp + fp) else NA_real_,
    dss_recall = tp / (tp + fn), dss_F1 = 2 * tp / (2 * tp + fp + fn))

  # Both forecast decisions use the same test observations. Score their
  # predictive means against known intensities separately from count errors.
  forecast <- function(decision, prefix) {
    fields <- c("count_MAE", "count_RMSE", "mean_neg_log_prob", "coverage95", "width95")
    out <- score$scores[score$scores$summary == decision, fields, drop = FALSE]
    mu <- score$predictions[[decision]]$mean
    target <- input$truth_lambda[te, , drop = FALSE]
    stopifnot(nrow(out) == 1L, identical(dim(mu), dim(target)), all(is.finite(mu)),
              all(is.finite(target)))
    out$intensity_RMSE <- rmse(mu - target)
    out$intensity_MAE <- mean(abs(mu - target))
    names(out) <- paste0(prefix, names(out))
    rownames(out) <- NULL
    out
  }
  metrics <- cbind(metrics, screen(links$active, links$active_probability, "screen_"),
    screen(links$dynamic, links$dynamic_probability, "dynamic_screen_"),
    forecast("continuous", ""))
  if (amplitude) {
    names(metrics) <- sub("^dss_", "amplitude_", names(metrics))
    names(links) <- sub("^dss_", "amplitude_", names(links))
  } else metrics <- cbind(metrics, forecast("paired_1se", "dss_"))
  list(metrics = metrics, links = links)
}
