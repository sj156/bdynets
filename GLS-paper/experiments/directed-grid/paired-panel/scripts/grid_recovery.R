grid_median <- function(x) if (any(is.finite(x))) stats::median(x[is.finite(x)]) else NA_real_

# Identifiable total coefficient. The matrix product averages L_s beta_st
# jointly over posterior draws, preserving their posterior dependence.
grid_training_estimate <- function(fit, train_length) {
  if (identical(fit$method, "lasso")) {
    return(list(theta = matrix(fit$coefficients, nrow = length(fit$coefficients),
                               ncol = train_length),
                amplitude = abs(fit$coefficients)))
  }
  center <- colMeans(fit$theta_bar)
  if (fit$method %in% c("static_physical","adaptive_static_physical")) {
    theta <- matrix(center, length(center), train_length)
  } else {
    paths <- fit$beta_path[, -1L, 1L]
    stopifnot(ncol(paths) == train_length)
    theta <- crossprod(fit$L[,,1L], paths) / nrow(paths) + center
  }
  # The sampler stored RMS over these same training times for each draw.
  list(theta = theta, amplitude = colMeans(fit$amplitude))
}

grid_recovery <- function(input, estimate, scales, selections) {
  tr <- input$split$train
  truth <- input$truth_theta[, tr, drop = FALSE]
  truth_A <- sqrt(rowMeans(truth^2))
  active <- truth_A > 0
  pairs <- input$pairs
  mean_truth <- rowMeans(truth)
  true_centered <- truth - mean_truth
  true_norm <- sqrt(rowSums(true_centered^2))
  groups <- list(all = rep(TRUE, nrow(pairs)), active = active, inactive = !active,
    cross = pairs$source != pairs$target, self = pairs$source == pairs$target,
    one_hop = pairs$hop == 1L, two_hop = pairs$hop == 2L,
    distant = pairs$hop > 2L | !is.finite(pairs$hop), positive = active & mean_truth > 0,
    negative = active & mean_truth < 0)
  summaries <- pair_results <- list()
  for (name in names(scales)) {
    estimated <- estimate$theta * scales[[name]]
    amplitude <- estimate$amplitude * abs(scales[[name]])
    centered <- estimated - rowMeans(estimated)
    norm <- sqrt(rowSums(centered^2))
    correlation <- rep(NA_real_, nrow(truth))
    # Ignore effectively constant vectors (including constant truth or an exact
    # zero DSS coefficient); a temporal correlation is undefined for them.
    varies <- true_norm > 1e-12 * pmax(truth_A, 1e-12) * sqrt(ncol(truth)) &
      norm > 1e-12 * pmax(sqrt(rowMeans(estimated^2)), 1e-12) * sqrt(ncol(truth))
    correlation[varies] <- rowSums(true_centered * centered)[varies] /
      (true_norm[varies] * norm[varies])
    sq_error <- rowMeans((estimated - truth)^2)
    selection <- selections[[name]]
    ratio <- ifelse(active, amplitude / truth_A, NA_real_)
    matching <- rowSums(sign(estimated) == sign(truth) & truth != 0)
    nonzero <- rowSums(truth != 0)
    pair_results[[name]] <- data.frame(summary = name, target = pairs$target,
      source = pairs$source, hop = pairs$hop, pair_class = pairs$pair_class,
      true_active = active, selected = selection, true_amplitude = truth_A,
      estimated_amplitude = amplitude, amplitude_ratio = ratio,
      trajectory_RMSE = sqrt(sq_error), trajectory_correlation = correlation,
      sign_accuracy = ifelse(nonzero > 0, matching / nonzero, NA_real_))
    summaries[[name]] <- do.call(rbind, lapply(names(groups), function(group) {
      use <- which(groups[[group]])
      yes <- active[use]
      pick <- selection[use]
      tp <- sum(yes & pick); fp <- sum(!yes & pick); fn <- sum(yes & !pick)
      denom <- sum(nonzero[use])
      div <- function(a, b) if (b > 0) a / b else NA_real_
      data.frame(summary = name, group = group, pairs = length(use), active_pairs = sum(yes),
        selected_pairs = sum(pick), TP = tp, FP = fp, FN = fn, TN = sum(!yes & !pick),
        precision = div(tp, tp+fp), recall = div(tp, tp+fn), F1 = div(2*tp, 2*tp+fp+fn),
        trajectory_RMSE = if (length(use)) sqrt(mean(sq_error[use])) else NA_real_,
        amplitude_bias = if (length(use)) mean(amplitude[use]-truth_A[use]) else NA_real_,
        amplitude_ratio = grid_median(ratio[use]), trajectory_correlation = grid_median(correlation[use]),
        correlation_pairs = sum(is.finite(correlation[use])), sign_accuracy = div(sum(matching[use]), denom))
    }))
  }
  list(recovery = do.call(rbind, summaries), pair_recovery = do.call(rbind, pair_results),
       training_mean_trajectory = estimate$theta, training_amplitude = estimate$amplitude)
}
