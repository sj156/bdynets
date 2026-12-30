# One row per admitted (receiver, source, lag). No coefficients are
# allocated for excluded pairs. The internal order is receiver-major.
.agls_dictionary <- function(k, lags, pairs) {
  if (!is.null(pairs)) {
    if (!is.null(lags)) stop("Supply pairs or lags, not both.")
    if (!is.data.frame(pairs) || !nrow(pairs) ||
        !all(c("source", "target") %in% names(pairs))) stop("Invalid pairs dictionary.")
    if (is.null(pairs$lag)) pairs$lag <- 1L
    for (key in c("source", "target", "lag")) {
      x <- pairs[[key]]
      hi <- if (key == "lag") .Machine$integer.max else k
      if (!is.numeric(x) || !is.null(dim(x)) || any(!is.finite(x) | x < 1 | x > hi | x != floor(x)))
        stop("Invalid pair ", key, ".")
      pairs[[key]] <- as.integer(x)
    }
    if (anyDuplicated(pairs[c("target", "source", "lag")])) stop("Duplicate ordered pair and lag.")
    if (any(tabulate(pairs$target, k) == 0L)) stop("Supply lag predictors for every receiver.")
    lags <- sort(unique(pairs$lag))
  } else {
    lags <- .gls_validate_lags(if (is.null(lags)) 1L else lags)
    pairs <- expand.grid(source = seq_len(k), lag = lags, target = seq_len(k),
                         KEEP.OUT.ATTRS = FALSE)
  }
  pairs <- pairs[order(pairs$target, pairs$lag, pairs$source), c("target", "source", "lag")]
  rownames(pairs) <- NULL
  pairs$pair_id <- seq_len(nrow(pairs))
  pairs$predictor <- as.integer(pairs$source + k * (match(pairs$lag, lags) - 1L))
  pairs[c("pair_id", "target", "source", "lag", "predictor")]
}

.agls_design <- function(Y, tr, pre_history, align, lags, series, allow_imputed = FALSE) {
  if (is.null(align)) {
    maxlag <- max(lags)
    if (is.null(pre_history) && maxlag > 1L) {
      if (min(tr) <= maxlag) stop("Provide pre_history through the largest lag.")
      # Only unmodelled rows are padded. No padded entry enters a forecast.
      pre_history <- Y[rep(1L, maxlag), , drop = FALSE]
    }
    ans <- gls_lag_predictors(Y, tr, pre_history, lags)
    h <- rbind(pre_history, Y)
    ans$next_log <- unlist(lapply(lags, function(i) log1p(h[nrow(h) + 1L - i, ])),
                           use.names = FALSE)
  } else {
    if (!is.null(pre_history)) stop("Supply only one of pre_history and lag_counts.")
    if (!is.list(align) || anyDuplicated(names(align)) ||
        !setequal(names(align), as.character(lags)))
      stop("Name each aligned lag_counts matrix by its lag.")
    blocks <- lapply(align[as.character(lags)], function(x) {
      if (!is.matrix(x) || !is.numeric(x) || !identical(dim(x), dim(Y)) ||
          any(!is.finite(x) | x < 0) || (!allow_imputed && any(x != floor(x))) ||
          (!is.null(colnames(x)) && !identical(colnames(x), series)))
        stop("lag_counts must contain count matrices in series order matching Y.")
      log1p(x)
    })
    ans <- .gls_scale_lags(do.call(cbind, unname(blocks)), tr)
  }
  ans$lags <- lags
  ans$aligned <- !is.null(align)
  ans
}

# Reuse the package's compiled sparse multiplication. Dense one-lag fits
# keep the original BLAS path and draw ordering.
.agls_product <- function(X, coef, layout) {
  if (layout$dense) return(X %*% matrix(coef, nrow = ncol(X)))
  .gls_multiply(X, layout$predictor, layout$target, as.numeric(coef), layout$k)
}

.agls_layout <- function(pairs, k) {
  m <- nrow(pairs)
  target <- pairs$target
  counts <- tabulate(target, k)
  dense <- m == k * k && all(pairs$predictor == rep(seq_len(k), k)) && all(counts == k)
  # In draw b, a receiver intercept precedes its static terms.
  intercept <- seq_len(k) + c(0L, head(cumsum(counts), -1L))
  terms <- seq_len(m) + target
  # In proposal vectors the loadings follow the static terms per receiver.
  static <- seq_len(m) + c(0L, head(cumsum(counts), -1L))[target]
  dynamic <- static + counts[target]
  member <- integer(2L * m)
  member[static] <- member[dynamic] <- seq_len(m)
  list(k = k, m = m, target = target, predictor = pairs$predictor, dense = dense,
       intercept = intercept, terms = terms, static = static, dynamic = dynamic,
       member = member, reg_intercept = intercept * 2L - seq_len(k),
       reg_terms = seq_len(m * 2L) + target[member],
       cols = split(pairs$predictor, target), by_target = split(seq_len(m), target))
}
