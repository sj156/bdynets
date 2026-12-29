# Full-bracket slice in the upper-tail probability of a half-normal scale.
# The common state can start tens of prior SDs away from zero. Its upper
# tail can then underflow even when the likelihood and scale are finite.
# Draw uniformly on [exp(left), exp(right)] by factoring out exp(right).
# All comparisons and quantile inversions stay on the log probability scale.
.agls_tail_move <- function(q, q0, ll, unit) {
  logx <- stats::pnorm(q / q0, lower.tail = FALSE, log.p = TRUE)
  threshold <- ll(q * unit) - stats::rexp(1L)
  if (!is.finite(logx) || !is.finite(threshold)) stop("Invalid common scale slice.")
  left <- -Inf
  right <- log(.5)
  # An extreme tail can require roughly -logx successive bracket shrinks.
  for (i in seq_len(100000L)) {
    u <- stats::runif(1L)
    z <- right + log(u + (1 - u) * exp(left - right))
    trial <- q0 * stats::qnorm(z, lower.tail = FALSE, log.p = TRUE)
    if (isTRUE(ll(trial * unit) >= threshold)) return(trial)
    if (z < logx) left <- z else right <- z
  }
  stop("Common scale log-tail slice failed.")
}
