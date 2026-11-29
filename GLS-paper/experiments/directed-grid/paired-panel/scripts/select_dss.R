# Time-ordered validation, with a sparsity preference within one paired SE.
# Columns of losses are candidates and rows are successive validation times.
select_divvy_dss_path <- function(losses, sizes, block = 8L) {
    losses <- as.matrix(losses)
    n <- nrow(losses)
    stopifnot(n >= block, block >= 1L, ncol(losses) == length(sizes),
              !anyNA(sizes), all(is.finite(losses)))
    means <- colMeans(losses)
    best <- order(means, sizes, seq_along(sizes))[1L]
    diffs <- sweep(losses, 1L, losses[, best], "-")
    # Variance of the mean under independently sampled circular block starts.
    # All possible starts enter equally, including for the last partial block.
    sum_var <- function(k) {
        if (!k) return(numeric(ncol(losses)))
        totals <- matrix(0, n, ncol(losses))
        for (shift in seq.int(0L, k - 1L)) {
            index <- ((seq_len(n) - 1L + shift) %% n) + 1L
            totals <- totals + diffs[index, , drop = FALSE]
        }
        colMeans(sweep(totals, 2L, colMeans(totals), "-")^2)
    }
    paired_se <- sqrt((n %/% block) * sum_var(block) + sum_var(n %% block)) / n
    passing <- which(means - means[best] <= paired_se)
    pick <- passing[order(sizes[passing], means[passing], passing)[1L]]
    list(pick = pick, best = best, loss = means, paired_se = paired_se,
         eligible = seq_along(sizes) %in% passing)
}
