# Model adapters for scalar count kernels. Older saved study controls and
# multi-factor models retain their R recursions.
.gls_scalar_cpp <- function(cfg, rank) {
  identical(cfg$backend, "cpp") && rank == 1L
}

.gls_study_newton <- function(Y, H, offset, discount, cfg, mean = 0, variance = 1) {
  .count_newton_path(Y, H, offset, discount, mean, variance, cfg$reference_eta_limit,
                     cfg$reference_newton_tolerance, cfg$reference_newton_max_iterations)
}

.gls_study_ffbs_cpp <- function(ystar, omega, offset, H, W) {
  draw <- .gls_ffbs(ystar - offset, H, omega, W)
  # The shared FFBS uses C0 - B0*C0. The study uses C0 - B0*R0*B0.
  # Adjust only the time-zero innovation for the effect of Cholesky jitter.
  R0 <- 1 + W[1L]
  B0 <- (1 / sqrt(R0 + 1e-10))^2
  mean0 <- B0 * draw[1L]
  scale <- sqrt((1 - (B0 * R0) * B0 + 1e-10) / (1 - B0 + 1e-10))
  matrix(c(mean0 + scale * (attr(draw, "initial") - mean0), as.numeric(draw)), ncol = 1L)
}

# The reference path is deterministic and independent of sampled states.
# W[t] depends only on counts strictly before t, even when computed in batch.
.gls_general_roll <- function(Y, design, shape, beta, ref, discount, evolution) {
  W <- if (evolution == "unit") rep(1, nrow(Y)) else
    .gls_reference(Y, design$H, design$base, as.double(discount),
                   as.double(c(ref$m, ref$C)), FALSE)$W
  .count_roll(Y, design$H, design$base, shape, W, beta, -15, 12, 0, BayesLogit::rpg)
}

.gls_study_roll <- function(Y, H, offset, shape, beta, mean, variance, discount, cfg) {
  W <- .gls_study_newton(Y, H, offset, discount, cfg, mean, variance)$W
  .count_roll(Y, H, offset, shape, W, beta, cfg$intensity_lower, cfg$intensity_upper,
              1e-10, BayesLogit::rpg)
}

# Both engines use a draw-averaged weighted Gram matrix. Keep all predictors
# in the intensity, then restrict the Gram matrix to free coefficients.
.gls_projection_objective <- function(fit, X, Q, draws, sources, k, cfg, B,
                                      fixed = rep(FALSE, length(sources)),
                                      time_zero = FALSE, lower = -10, upper = 10,
                                      scale = 1) {
  rank <- ncol(fit$final_beta)
  native <- .gls_scalar_cpp(cfg, rank)
  times <- seq_len(nrow(X)) + as.integer(time_zero)
  n <- length(draws) * nrow(X)
  if (native) states <- matrix(fit$beta_path[draws, times, 1L], length(draws))
  objective <- vector("list", k)
  for (a in seq_len(k)) {
    ii <- which(fit$pairs$target == a)
    m <- length(ii)
    x <- X[, sources[ii], drop = FALSE]
    if (native && m > 0L) {
      coeff <- if (is.null(B)) matrix(0, length(draws), m) else B[draws, ii, drop = FALSE]
      gamma <- if (ncol(Q)) matrix(fit$gamma[draws, a, ], length(draws)) else
        matrix(numeric(), length(draws), 0L)
      G <- .count_projection_gram(x, coeff, matrix(fit$L[draws, ii, 1L], length(draws)),
        states, Q, gamma, fit$alpha[draws, a], as.numeric(fit$nb_size[draws]),
        cfg$dss_weight, lower, upper, scale)
    } else {
      G <- matrix(0, m, m)
      for (s in draws) {
        beta <- matrix(fit$beta_path[s, times, ], nrow(X), rank)
        Ls <- matrix(fit$L[s, ii, ], m, rank)
        theta <- beta %*% t(Ls)
        if (!is.null(B)) theta <- sweep(theta, 2L, B[s, ii], "+")
        U <- theta * x
        base <- fit$alpha[s, a] + if (ncol(Q)) as.numeric(Q %*% fit$gamma[s, a, ]) else 0
        w <- .gls_dss_weights(base + rowSums(U), cfg$dss_weight, fit$nb_size[s],
                              lower, upper, scale)
        G <- G + crossprod(U * sqrt(w))
      }
    }
    free <- !fixed[ii]
    G <- G[free, free, drop = FALSE] / n
    # The response is the sum of the free columns: U'Wy = G 1.
    objective[[a]] <- list(ii = ii[free], G = G, cv = rowSums(G), yy = sum(G))
  }
  objective
}
