# Run from divvy-graphmode-pilot with Rscript --vanilla check-kernel.R.
# Compare the V5-E-A state update to dense Gaussian conditioning. All inputs
# are synthetic. No station data or fitted chains enter this test.
if (!exists("gp_check", mode = "function")) source("compile.R")

inverse_trigamma_reference <- function(v) {
    log_shape <- uniroot(function(x) log(trigamma(exp(x))) - log(v),
                         c(-30, 30), tol = 1e-13)$root
    exp(log_shape)
}

dense_reference <- function(s, n, k, d, a, m0) {
    nt <- length(a)
    p <- k + 1L
    stopifnot(length(s) == nt + 24L, n > 0L || all(s == 0))
    x <- if (n == 0L) numeric(length(s)) else log1p(s / n)
    lagged <- vapply(seq_len(k), function(lag) x[24L + seq_len(nt) - lag],
                     numeric(nt))
    phase <- 2 * pi * (seq_len(nt) - 1L) / 24
    harmonics <- do.call(cbind, lapply(1:3, function(j) {
        cbind(cos(j * phase), sin(j * phase))
    }))
    F <- cbind(1, lagged)

    # The guide gives the innovation covariances only. The random walk's
    # unconditional covariance at hour t is C0 + W1 + ... + Wt.
    guide <- diag(c(1, rep(0.5, k)))
    cumulative <- guide
    prior <- vector("list", nt)
    for (t in seq_len(nt)) {
        f <- F[t, ]
        info <- inverse_trigamma_reference(drop(f %*% guide %*% f))
        delta <- d + (1 - d) * 2^(-info)
        cumulative <- cumulative + (1 / delta - 1) * guide
        prior[[t]] <- cumulative
        guide <- guide / delta
        if (n > 0 && s[24L + t] > 0) {
            v <- drop(f %*% guide %*% f)
            b <- drop(guide %*% f) / v
            v_post <- trigamma(inverse_trigamma_reference(v) + s[24L + t])
            guide <- guide + tcrossprod(b) * (v_post - v)
        }
    }

    # Joint covariance of (theta_T, gamma, m_1, ..., m_T). The random walk
    # gives Cov(theta_i, theta_j) = Var(theta_min(i,j)).
    end <- seq_len(p + 6L)
    signal <- p + 6L + seq_len(nt)
    joint <- matrix(0, p + 6L + nt, p + 6L + nt)
    joint[seq_len(p), seq_len(p)] <- prior[[nt]]
    seasonal <- p + seq_len(6L)
    joint[seasonal, seasonal] <- diag(0.2^2, 6L)
    joint[signal, signal] <- 0.2^2 * tcrossprod(harmonics)
    for (t in seq_len(nt)) {
        joint[end, signal[t]] <- c(prior[[t]] %*% F[t, ], 0.2^2 * harmonics[t, ])
        for (j in seq_len(nt)) {
            joint[signal[t], signal[j]] <- joint[signal[t], signal[j]] +
                drop(F[t, ] %*% prior[[min(t, j)]] %*% F[j, ])
        }
    }
    joint[signal, end] <- t(joint[end, signal])
    marginal <- joint[signal, signal] + diag(0.01, nt)
    residual <- a - m0
    ll <- -0.5 * (nt * log(2 * pi) + as.numeric(determinant(marginal)$modulus) +
                  drop(crossprod(residual, solve(marginal, residual))))
    gain <- joint[, signal] %*% solve(marginal)
    mu <- c(m0, numeric(p + 5L), rep(m0, nt)) + drop(gain %*% residual)
    post <- joint - gain %*% joint[signal, ]
    list(ll = ll, C = guide, mu = mu, V = (post + t(post)) / 2,
         last_design = c(F[nt, ], harmonics[nt, ]))
}

check_case <- function(n, k, d, nt, draws = 6000L) {
    m0 <- log(2.4) - 0.005
    s <- if (n > 0) as.numeric((seq_len(24L + nt)^2 + 7) %% (4 * n + 3))
         else numeric(24L + nt)
    if (n > 0) s[24L + c(2L, 6L)] <- 0
    a <- m0 + 0.4 * sin(seq_len(nt) * 0.8) - 0.2 * cos(seq_len(nt) * 0.3)
    ref <- dense_reference(s, n, k, d, a, m0)
    ans <- gp_check(s, n, k, d, a, m0, draws)
    stopifnot(length(ans$ll) == 1L,
              identical(dim(ans$C), dim(ref$C)),
              identical(dim(ans$samples), c(draws, k + 7L)),
              identical(dim(ans$signals), c(draws, nt)))
    ll_error <- abs(ans$ll - ref$ll)
    guide_error <- max(abs(ans$C - ref$C))
    last_error <- max(abs(ans$signals[, nt] - ans$samples %*% ref$last_design))

    # The last signal is deterministic given the final state. Drop that
    # redundant coordinate, then check all remaining means and covariances
    # in standardized coordinates, including cross-time dependence.
    keep <- seq_len(length(ref$mu) - 1L)
    samples <- cbind(ans$samples, ans$signals)[, keep]
    deviations <- sweep(samples, 2L, ref$mu[keep], "-")
    whitened <- t(forwardsolve(t(chol(ref$V[keep, keep])), t(deviations)))
    identity <- diag(length(keep))
    mean_z <- max(abs(colMeans(whitened))) * sqrt(draws)
    cov_z <- max(abs(cov(whitened) - identity) * sqrt((draws - 1L) / (1 + identity)))
    cat(sprintf(paste0("n=%d k=%d T=%d draws=%d  |ll error|=%.3g  max |C error|=%.3g",
                       "  last signal error=%.3g  max mean z=%.2f  max covariance z=%.2f\n"),
                n, k, nt, draws, ll_error, guide_error, last_error, mean_z, cov_z))
    stopifnot(ll_error < 1e-7, guide_error < 1e-8, last_error < 1e-8,
              mean_z < 6, cov_z < 6)
}

set.seed(20261223)
check_case(n = 4L, k = 1L, d = 0.91, nt = 12L)
check_case(n = 17L, k = 10L, d = 0.979, nt = 15L)
check_case(n = 0L, k = 3L, d = 0.85, nt = 9L)
