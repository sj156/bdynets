# Fixed over all groups and sweeps. Keep the public expert object unchanged.
.gmde_cache_design <- function(expert) {
  expert$gram <- .gram(expert$white_design)
  expert$prior_fit <- as.vector(expert$design %*% expert$prior$m0)
  expert
}

# Work in prior-white coordinates: beta = m0 + root %*% z.
# This is the exact static precision update, without forming C0^-1 or jitter.
.gmde_gaussian_conditional <- function(expert, N, S, sigma2) {
  if (is.null(expert$gram)) expert <- .gmde_cache_design(expert)
  A <- expert$white_design
  precision <- (N / sigma2) * expert$gram
  if (any(!is.finite(precision))) {
    # Scaling the design first may avoid overflow for extreme magnitudes.
    precision <- .gram(sqrt(N / sigma2) * A)
  }
  diag(precision) <- diag(precision) + 1
  R <- .gmde_chol(precision, "Static posterior precision")
  h <- crossprod(A, (S - N * expert$prior_fit) / sigma2)
  white_mean <- backsolve(R, backsolve(R, h, transpose = TRUE))
  mean <- as.vector(expert$prior$m0 + expert$root %*% white_mean)
  if (any(!is.finite(mean))) stop("Static posterior mean overflow.")
  list(mean = mean, precision_chol = R, root = expert$root)
}

.gmde_gaussian_draw <- function(conditional) {
  as.vector(conditional$mean + conditional$root %*%
              backsolve(conditional$precision_chol,
                        stats::rnorm(length(conditional$mean))))
}

.gmde_variance_draw <- function(shape, scale) {
  value <- 1 / stats::rgamma(1L, shape = shape, rate = scale)
  if (!is.finite(value) || value <= 0)
    stop("Inverse-gamma draw is not representable; no clipping was applied.")
  value
}

.gmde_expert_update <- function(Y, Z, sufficient, sigma2, expert, K) {
  beta <- matrix(0, K, ncol(expert$design))
  for (k in seq_len(K)) {
    N <- sufficient$N[k]
    if (N == 0L) {
      beta[k, ] <- expert$prior$m0 + expert$root %*% stats::rnorm(ncol(beta))
      sigma2[k] <- .gmde_variance_draw(expert$prior$variance$shape,
                                  expert$prior$variance$scale)
    } else {
      beta[k, ] <- .gmde_gaussian_draw(.gmde_gaussian_conditional(
        expert, N, sufficient$S[k, ], sigma2[k]))
      residual <- t(Y[Z == k, , drop = FALSE]) - as.vector(expert$design %*% beta[k, ])
      sigma2[k] <- .gmde_variance_draw(expert$prior$variance$shape + N * ncol(Y) / 2,
                                  expert$prior$variance$scale + sum(residual^2) / 2)
    }
  }
  list(beta = beta, sigma2 = sigma2, eta = beta %*% t(expert$design))
}
