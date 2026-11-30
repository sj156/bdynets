# Hand-check target-wise and pair-weighted incoming-neighbor recovery.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
shared <- dirname(dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE))))
source(file.path(shared, "methods.R"))
source(file.path(shared, "01-graph-error", "neighbor-recovery.R"))
k <- 4L
A <- matrix(0, k, k)
A[cbind(c(2, 3, 3, 4), c(3, 1, 4, 1))] <- 1
supplied <- A
supplied[cbind(c(2, 4), c(3, 1))] <- 0
supplied[cbind(c(2, 4), c(1, 3))] <- 1
graph <- bdynets::gls_graph(data.frame(name = letters[1:k]), supplied)
panel <- list(Y = matrix(0, 7, k), split = list(train = 1:4), graph = graph,
  true_A = A, base = 0.2*diag(k) + 0.3*A/pmax(rowSums(A), 1),
  modulation = 0*A, factor = numeric(7), generating_scale = rep(1, k))
chosen <- diag(TRUE, k)
chosen[cbind(c(2,3,3), c(3,1,4))] <- TRUE
chosen[cbind(c(1,1,2,4), c(2,3,1,3))] <- TRUE
pairs <- bdynets::gls_all_pairs(graph)
pairs <- pairs[rev(seq_len(nrow(pairs))), ]
scale <- c(1, 2, 0.5, 3)
score <- function(pairs) {
  at <- cbind(pairs$target, pairs$source)
  trajectory <- matrix(panel$base[at] * scale[pairs$source], 4, nrow(pairs), byrow = TRUE)
  study1_neighbor_recovery(panel, pairs, trajectory, chosen[at], scale)
}
result <- score(pairs)
get_metric <- function(r, window, metric, field = "value") {
  row <- r[r$window == window & r$metric == metric, field]
  stopifnot(length(row) == 1L)
  row
}
stopifnot(get_metric(result, "pairs-cross", "recall") == 3/4,
  get_metric(result, "pairs-cross", "selected") == 7,
  get_metric(result, "pairs-removed", "recall") == 1/2,
  get_metric(result, "pairs-inserted", "selection_rate") == 1,
  get_metric(result, "incoming-all", "recall") == 2/3,
  get_metric(result, "incoming-all", "recall", "cells") == 3,
  get_metric(result, "incoming-all", "false_positives") == 1,
  get_metric(result, "incoming-all", "false_positives", "cells") == 4,
  is.na(get_metric(result, "incoming-degree-0", "recall")),
  get_metric(result, "incoming-degree-0", "recall", "cells") == 0,
  get_metric(result, "incoming-degree-0", "false_positives") == 2,
  get_metric(result, "incoming-degree-0", "false_positives", "cells") == 1,
  get_metric(result, "incoming-degree-1", "recall") == 1/2,
  get_metric(result, "incoming-degree-1", "recall", "cells") == 2,
  get_metric(result, "incoming-degree-1", "false_positives") == 1,
  get_metric(result, "incoming-degree-2", "recall") == 1,
  get_metric(result, "incoming-degree-2", "false_positives") == 0,
  !any(grepl("lag|self", result$window)))
# Restricted models implicitly exclude every source outside their dictionary.
restricted <- score(pairs[pairs$hop <= 1, ])
stopifnot(get_metric(restricted, "pairs-removed", "recall") == 0,
  get_metric(restricted, "incoming-degree-0", "false_positives") == 0,
  get_metric(restricted, "incoming-degree-1", "recall") == 0)
# Self selection must leave every incoming-cross-neighbor score unchanged.
diag(chosen) <- FALSE
stopifnot(identical(score(pairs), result))
cat("Study 1 directed incoming-neighbor recovery, degree groups, isolates and restricted sources passed.\n")
