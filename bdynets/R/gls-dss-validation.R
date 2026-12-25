# Marginal count mass is averaged over draws before taking logs.
gls_dss_validation_loss <- function(observed, lambda,
    criterion = c("mean_neg_log_prob", "poisson_deviance"), nb_size = NULL) {
  criterion <- match.arg(criterion)
  shape <- dim(lambda)
  stopifnot(length(shape) == 3L, shape[3L] >= 1L, identical(dim(observed), shape[1:2]))
  if (criterion == "poisson_deviance")
    return(rowMeans(poisson_deviance(observed, rowMeans(lambda, dims = 2L))))
  if (!is.null(nb_size) && (!is.numeric(nb_size) || length(nb_size) != shape[3L] ||
      any(!is.finite(nb_size) | nb_size <= 0)))
    stop("Supply one positive finite NB size per draw.")
  log_sum <- matrix(-Inf, shape[1L], shape[2L])
  for (i in seq_len(shape[3L])) {
    term <- if (is.null(nb_size)) stats::dpois(observed, lambda[, , i], log = TRUE) else
      stats::dnbinom(observed, size = nb_size[i], mu = lambda[, , i], log = TRUE)
    peak <- pmax(log_sum, term)
    ok <- is.finite(peak)
    log_sum[ok] <- peak[ok] + log1p(exp(-abs(log_sum[ok] - term[ok])))
  }
  log(shape[3L]) - rowMeans(log_sum)
}

# Time-ordered validation, with a sparsity preference within one paired SE.
# Columns of losses are candidates and rows are successive validation times.
gls_dss_one_se <- function(losses, sizes, block = 8L) {
    losses <- as.matrix(losses)
    n <- nrow(losses)
    block <- min(block, max(1L, n %/% 2L))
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
    list(block = block, pick = pick, best = best, loss = means, paired_se = paired_se,
         eligible = seq_along(sizes) %in% passing)
}
