# Apply Study 1's neighbor scoring to the same one-lag fitting routine used by
# the original graph-error comparison. Only the post-fit scoring function varies.
study1_fit_neighbors <- function(...) {
  fitter <- fit_experiment_method
  environment(fitter) <- environment()
  coefficient_metrics <- study1_neighbor_recovery
  fitter(...)
}

study1_neighbor_recovery <- function(panel, pairs, trajectory, selected, scale) {
  # Preserve the established pair-weighted comparisons against the supplied map.
  by_edge <- coefficient_metrics(panel, pairs, trajectory, selected, scale)
  by_edge <- by_edge[by_edge$window %in% c("pairs-cross", "pairs-one-hop",
    "pairs-removed", "pairs-inserted") &
    by_edge$metric %in% c("recall", "precision", "selection_rate", "selected"), ]

  truth <- panel$true_A != 0
  k <- nrow(truth)
  pos <- cbind(pairs$target, pairs$source)
  stopifnot(identical(dim(truth), c(k, k)),
            all(is.finite(pos) & pos == floor(pos) & pos >= 1L & pos <= k),
            !anyDuplicated(pairs[c("target", "source")]),
            is.logical(selected), length(selected) == nrow(pairs), !anyNA(selected))
  chosen <- matrix(FALSE, k, k)
  chosen[pos] <- selected
  diag(chosen) <- diag(truth) <- FALSE
  degree <- rowSums(truth)
  recovered <- rowSums(chosen & truth)
  false_positives <- rowSums(chosen & !truth)
  sites <- seq_len(k)
  groups <- c(list(all = sites), split(sites, degree))
  names(groups)[-1L] <- paste0("degree-", names(groups)[-1L])
  by_site <- lapply(names(groups), function(group) {
    ids <- groups[[group]]
    nonempty <- ids[degree[ids] > 0]
    recall <- if (length(nonempty)) mean(recovered[nonempty]/degree[nonempty]) else NA_real_
    data.frame(window = paste0("incoming-", group), metric = c("recall", "false_positives"),
      value = c(recall, mean(false_positives[ids])), cells = c(length(nonempty), length(ids)))
  })
  rbind(by_edge, do.call(rbind, by_site))
}
