# Regularized horseshoe deviations for the series intercepts.
.gls_pooling_initial <- function(Y) {
  level <- mean(Y)
  prior_mean <- log(if (level > 0) level else 0.1)
  slab <- 0.5
  list(mean = prior_mean, prior_mean = prior_mean, prior_precision = 1/9,
       slab = slab, log_global = log(slab), log_local = matrix(0, ncol(Y), 1L),
       precision = matrix(2 / slab^2, ncol(Y), 1L))
}

# Gaussian augmented-data proposal for the common regression. Moving the common
# level shifts every intercept by the same amount, preserving all deviations.
# Each calling engine applies its own factor-evolution MH correction.
.gls_shared_calendar_draw <- function(ystar, omega, Q, offset, dynamic, alpha,
                                      gamma, pooling, step) {
  U <- cbind(1, Q)
  current <- c(pooling$mean, gamma[1L, ])
  prior <- c(pooling$prior_precision, rep(1, ncol(Q)))
  residual <- sweep(ystar - offset - dynamic, 1L, drop(U %*% current), "+")
  precision <- crossprod(U, U * rowSums(omega)) + diag(prior, nrow = length(prior))
  rhs <- crossprod(U, rowSums(omega * residual)) + prior * c(pooling$prior_mean, numeric(ncol(Q)))
  candidate <- as.numeric(.gls_pcn_precision(precision, rhs, current, step))
  delta <- candidate - current
  list(mean = candidate[1L], alpha = alpha + delta[1L],
       gamma = matrix(rep(candidate[-1L], each = length(alpha)), nrow = length(alpha)),
       offset = sweep(offset, 1L, drop(U %*% delta), "+"))
}

.gls_pooling_update <- function(state, alpha) {
  coefficients <- matrix(alpha, ncol = 1L)
  squared <- sweep(coefficients, 2L, state$mean, "-")^2
  local <- state$log_local
  global <- state$log_global
  precision <- function(z, g) {
    sweep(exp(-2 * sweep(z, 2L, g, "+")), 2L, 1 / state$slab^2, "+")
  }
  normal <- function(h) (log(h) - squared * h) / 2
  # Half-Cauchy density on log scale, including the Jacobian.
  log_hc <- function(x) -abs(x) - log1p(exp(-2 * abs(x)))
  h <- state$precision
  n <- nrow(local)
  for (step in 1:2) {
    z <- local + rnorm(length(local), sd = 1.05)
    proposed <- precision(z, global)
    ratio <- normal(proposed) - normal(h) + log_hc(z) - log_hc(local)
    take <- is.finite(proposed) & !is.na(ratio) & log(runif(length(z))) < ratio
    local[take] <- z[take]
    h[take] <- proposed[take]

    g <- global + rnorm(length(global), sd = 1.6 / sqrt(n))
    proposed <- precision(local, g)
    ratio <- colSums(normal(proposed) - normal(h)) +
      log_hc(g - log(state$slab)) - log_hc(global - log(state$slab))
    take <- !is.na(ratio) & log(runif(length(g))) < ratio
    global[take] <- g[take]
    h[, take] <- proposed[, take, drop = FALSE]
  }
  # Given the target coefficients the likelihood and reference covariance
  # are constant in their prior centre, so this Gaussian update is exact.
  total <- state$prior_precision + colSums(h)
  state$mean <- rnorm(length(total),
    (state$prior_precision * state$prior_mean + colSums(h * coefficients)) / total,
    1 / sqrt(total))
  state$log_global <- global
  state$log_local <- local
  state$precision <- h
  state
}
