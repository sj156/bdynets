.agls_allocation_reference <- function(y, H, off, discount) {
  .agls_splitReference(y, H, off, discount, c(0, 1))
}

# Conditional on counts with positive total n, the softmax denominator
# S^(-n) is the integral of u^(n-1)*exp(-u*S)/Gamma(n). Conditional on
# u the logits have exactly the Poisson kernels with common log offset.
.agls_allocation_exposure <- function(y, eta) {
  n <- rowSums(y)
  top <- apply(eta, 1L, max)
  use <- n > 0
  # At n=0 the multinomial likelihood is 1. A finite log zero avoids
  # 0*(-Inf) while giving floating point zero for the Poisson rate.
  u <- -1e6 - pmax(top, 0)
  u[use] <- log(stats::rgamma(sum(use), shape = n[use])) - top[use] -
    log(rowSums(exp(eta[use, , drop = FALSE] - top[use])))
  if (any(!is.finite(u))) stop("Nonfinite allocation exposure.")
  u
}

# The scale is the training mean for that stratum. The smooth link is
# approximately linear above zero on this scale, without clipping forecasts.
.agls_demand <- function(eta, scale) {
  .01 + scale * (pmax(eta, 0) + log1p(exp(-abs(5 * eta))) / 5)
}

.agls_total_mode <- function(x, y, scale, size, penalty, decay, b, huber = NULL) {
  w <- decay^rev(seq_along(y) - 1L)
  pen <- c(.01, penalty) * size
  # Subtract the prior center for the intercept only.
  prior <- c(1, rep(0, ncol(x) - 1L))
  objective <- function(z) {
    m <- .agls_demand(drop(x %*% z), scale)
    loss <- if (is.null(huber)) {
      -stats::dnbinom(y, mu = m, size = size, log = TRUE)
    } else {
      e <- abs((m - y) / scale)
      size * (.5 * pmin(e, huber)^2 + huber * pmax(0, e - huber))
    }
    .5 * sum(pen * (z - prior)^2) + sum(w * loss)
  }
  gradient <- function(z) {
    eta <- drop(x %*% z)
    m <- .agls_demand(eta, scale)
    score <- if (is.null(huber)) (m - y) / (m * (size + m)) * scale else
      pmax(-huber, pmin(huber, (m - y) / scale))
    g <- w * size * score * stats::plogis(5 * eta)
    pen * (z - prior) + as.numeric(crossprod(x, g))
  }
  o <- stats::optim(b, objective, gradient, method = "BFGS",
                    control = list(maxit = 250L, reltol = 1e-11))
  if (o$convergence != 0L || any(!is.finite(o$par))) stop("Total regression failed to converge.")
  o$par
}

.agls_fit_total <- function(spec, Y, tr) {
  keys <- c("slot", "x", "size", "penalty")
  if (!is.list(spec) || !all(keys %in% names(spec)) || anyDuplicated(names(spec)) ||
      any(!names(spec) %in% c(keys, "decay", "huber")))
    stop("Supply slot, x, size and penalty in total, with optional decay and huber.")
  slot <- spec$slot
  if (!(is.character(slot) || is.numeric(slot) || is.factor(slot)) || !is.null(dim(slot)) ||
      length(slot) != nrow(Y) || anyNA(slot) || any(!nzchar(as.character(slot))) ||
      (is.numeric(slot) && any(!is.finite(slot)))) stop("Invalid total strata.")
  slot <- as.character(slot)
  x <- spec$x
  if (!is.matrix(x) || !is.numeric(x) || nrow(x) != nrow(Y) || any(!is.finite(x)))
    stop("Invalid total predictors.")
  if (is.null(spec$decay)) spec$decay <- 1
  valid <- function(v,n) is.numeric(v) && is.null(dim(v)) && length(v) == n &&
    all(is.finite(v) & v > 0)
  if (!is.null(spec$huber) && !valid(spec$huber,1L)) stop("Invalid Huber threshold.")
  if (!valid(spec$size,1L) || !valid(spec$decay,1L) || spec$decay > 1 ||
      !valid(spec$penalty,ncol(x))) stop("Invalid total size, decay or penalties.")
  y <- rowSums(Y)
  lev <- unique(slot)
  opt <- matrix(0, length(lev), ncol(x) + 1L)
  scale <- numeric(length(lev))
  for (j in seq_along(lev)) {
    ix <- which(slot == lev[j])
    keep <- intersect(ix, tr)
    if (length(keep) < 3L) stop("Require at least three training rows per total stratum.")
    x[ix, ] <- sweep(x[ix, , drop = FALSE], 2L, colMeans(x[keep, , drop = FALSE]))
    scale[j] <- max(.5, mean(y[keep]))
    opt[j, ] <- .agls_total_mode(cbind(1, x[keep, , drop = FALSE]), y[keep],
               scale[j], spec$size, spec$penalty, spec$decay, c(1, rep(0,ncol(x))), spec$huber)
  }
  list(slot = match(slot, lev), x = cbind(1, x), scale = scale, coef = opt,
       size = spec$size, penalty = spec$penalty, decay = spec$decay, huber = spec$huber)
}

.agls_predict_total <- function(model, Y, tr, times) {
  y <- rowSums(Y)
  b <- model$coef
  out <- numeric(length(times))
  for (i in seq_along(times)) {
    t <- times[i]
    j <- model$slot[t]
    out[i] <- .agls_demand(sum(b[j, ] * model$x[t, ]), model$scale[j])
    # The forecast above is immutable. Refit only for later occurrences.
    if (i < length(times)) {
      ix <- which(model$slot == j & seq_along(y) >= min(tr) & seq_along(y) <= t)
      b[j, ] <- .agls_total_mode(model$x[ix, , drop = FALSE], y[ix],
        model$scale[j], model$size, model$penalty, model$decay, b[j, ], model$huber)
    }
  }
  out
}
