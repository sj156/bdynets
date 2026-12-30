# Training-only ridge Poisson start. The ridge is absent from the sampler.
# A shared history slope is identified by within-series deviations after
# projecting out each series' intercept and calendar regressors.
.agls_baseline_start <- function(y, Q, history) {
  M <- cbind(1, Q)
  J <- crossprod(M) + diag(.25, ncol(M))
  residual <- function(x) x - M %*% solve(J, crossprod(M, x))
  z <- log(y + .5)
  a <- 0
  offset <- matrix(0, nrow(y), ncol(y))
  if (!is.null(history)) {
    R <- residual(history)
    a <- sum(R * residual(z)) / (1 + sum(R^2))
    offset <- a * history
  }
  coef <- solve(J, crossprod(M, z - offset))
  for (j in seq_len(ncol(y))) {
    b <- coef[, j]
    for (it in 1:8) {
      eta <- c(M %*% b) + offset[, j]
      mu <- exp(pmin(eta, 30))
      delta <- solve(crossprod(M, M * mu) + diag(.25, ncol(M)),
                     crossprod(M, y[, j] - mu) - .25 * b)
      b <- c(b + delta / max(1, max(abs(M %*% delta))))
      if (max(abs(delta)) < 1e-6) break
    }
    coef[, j] <- b
  }
  list(alpha = coef[1, ], gamma = coef[-1, , drop = FALSE], slope = a)
}

.agls_history_basis <- function(history, Q, expanded) {
  if (is.null(history)) return(NULL)
  M <- cbind(1, Q)
  C <- if (expanded) solve(crossprod(M) + diag(1e-6, ncol(M)), crossprod(M, history)) else
    matrix(0, ncol(M), ncol(history))
  R <- history - M %*% C
  h <- if (expanded) rowMeans(R) else numeric(nrow(history))
  list(C = C, center = rowMeans(C), deviations = C - rowMeans(C),
       residual = R, h = h, design = matrix(R - h, ncol = 1))
}

# Hold coefficient + C*slope, pool mean + mean(C)*slope and h + r*slope
# fixed. The unit-Jacobian translation leaves a single residual predictor.
# Combine the Gaussian priors exactly, then correct for the reference below.
.agls_history_move <- function(basis, y, eta, pool, alpha, gamma, h, phi, q, slope) {
  M <- basis$center
  E <- basis$deviations
  prior <- c(1/9, rep(1, nrow(gamma)))
  center <- c(pool$mean, pool$calendar_mean)
  dev <- rbind(alpha, gamma) - center
  precision <- c(exp(-2 * pool$log_global), 1 / pool$calendar_variance)
  whiten <- function(x) (x - phi * c(0, head(x, -1L))) / q
  v <- whiten(basis$h)
  J <- 1 + sum(prior * M^2) + sum(E^2 * precision) + sum(v^2)
  g <- -slope + sum((center - c(pool$prior_mean, rep(0, nrow(gamma)))) * M * prior) +
    sum(E * dev * precision) + sum(v * whiten(h))
  # Recenter the scalar regression at the conditional prior mean.
  proposal <- .agls_regMoves(list(basis$design), matrix(y, ncol = 1L),
      matrix(eta, ncol = 1L) + basis$design * (g/J), 1 / sqrt(J), -g/J, Inf, .95)
  if (proposal$acc == 0) 0 else proposal$b[1] + g/J
}

# Conditional on standardized coefficients and local scales, scaling a
# whole group leaves just its half-Cauchy prior and the data likelihood.
# The uniform-angle slice is reversible for those terms. A second MH step
# corrects the discount reference variance, including its normalizer.
.agls_global_move <- function(X, layout, group, y, field, B, L, off, H, tau,
                              beta, ref, discount, reference = .agls_ref_path) {
  if (!any(group)) return(NULL)
  S <- .agls_product(X, B * group, layout)
  D <- .agls_product(X, L * group, layout)
  V <- S + D * beta[-1L]
  rate <- exp(off + H * beta[-1L] + field)
  score <- sum(y * V)
  objective <- function(x) {
    u <- tan(x) / tau - 1
    u * score - sum(rate * expm1(u * V))
  }
  t1 <- tan(.agls_slice(atan(tau), objective, 0, pi/2))
  r <- t1/tau
  op <- off + (r - 1) * S
  Hp <- H + (r - 1) * D
  rp <- reference(y, Hp, op, discount)
  lr <- .agls_log_ref(beta, rp) - .agls_log_ref(beta, ref)
  if (!is.finite(lr) || lr <= -rexp(1)) return(NULL)
  list(tau = t1, r = r, off = op, H = Hp, ref = rp)
}

# Conditional on standardized intercept deviations, the common mean,
# between-receiver SD and optional history slope form one small regression.
# Reject negative SD proposals to respect the half-normal prior. The
# caller applies the remaining reference-density correction.
.agls_intercept_move <- function(pool, alpha, history, slope, y, eta) {
  n <- nrow(y)
  s <- exp(pool$log_global)
  z <- (alpha - pool$mean) / s
  X <- cbind(1, rep(z, each = n))
  b <- c(pool$mean - pool$prior_mean, s)
  scales <- c(3, .agls_alpha_sd)
  if (!is.null(history)) {
    X <- cbind(X, c(history))
    b <- c(b, slope)
    scales <- c(scales, 1)
  }
  base <- c(eta) - X %*% b
  prop <- .agls_regMoves(list(X), matrix(y, ncol = 1L), base, scales, b, Inf, .99)
  if (prop$acc == 0 || prop$b[2L] <= 0) return(NULL)
  pool$mean <- pool$prior_mean + prop$b[1L]
  pool$log_global <- log(prop$b[2L])
  pool$precision[] <- prop$b[2L]^-2
  list(pool = pool, alpha = pool$mean + z * prop$b[2L],
       slope = if (is.null(history)) 0 else prop$b[3L],
       delta = matrix(X %*% (prop$b - b), nrow = n))
}

# In a joint regression block, each receiver's intercept and p calendar
# coefficients precede its ragged static and dynamic lag block.
.agls_joint_layout <- function(layout, p) {
  lead <- p + 1L
  start <- layout$reg_intercept + p * (seq_len(layout$k) - 1L)
  base <- rep(start, each = lead) + rep(0:p, layout$k)
  terms <- seq_along(layout$member) + lead * layout$target[layout$member]
  list(base = base, terms = terms)
}
