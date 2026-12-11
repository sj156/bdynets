# Give the lowest first-period counts the lowest initial expert numbers.
.gmde_first_count_start <- function(first_counts, node_ids, groups) {
    n <- length(first_counts)
    stopifnot(n > 0L, length(node_ids) == n, !anyNA(node_ids),
              !anyDuplicated(node_ids), all(is.finite(first_counts)),
              all(first_counts >= 0 & first_counts == floor(first_counts)),
              length(groups) == 1L, is.finite(groups), groups == floor(groups),
              groups >= 1L, groups <= n)
    sizes <- n %/% groups + as.integer(seq_len(groups) <= n %% groups)
    labels <- integer(n)
    labels[order(first_counts, node_ids)] <- rep(seq_len(groups), sizes)
    labels
}
