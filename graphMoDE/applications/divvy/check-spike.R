# Rscript --vanilla check-spike.R from the pilot directory.
# Independent R check of two saved draws' rolling, moment-matched predictions.
# The likelihood integrals use adaptive quadrature, without Gauss-Hermite nodes.
source("compile-prediction.R")
panel <- readRDS("input/panel.rds")
job <- readRDS(file.path(Sys.getenv("DIVVY_OUTPUT","results"),"graphMoDE-4.rds"))
station <- 9L
h <- 68L
train <- 168L
Y <- panel$Y[, seq_len(24L + train + h)]
m0 <- log(mean(Y[, 25:192])) - 0.005
inv_tri <- function(v) {
    exp(uniroot(function(l) log(trigamma(exp(l))) - log(v),
                c(-30, 30), tol = 1e-13)$root)
}

# For stability, integrate the exact density on either side of its mode
# in units of local curvature. The final log normalizer is a log PMF.
tilt_R <- function(mu, v, s, n) {
    l <- function(x) dnorm(x, mu, sqrt(v), log = TRUE) +
        dpois(s, n * exp(x), log = TRUE)
    b <- uniroot(function(x) s - n * exp(x) - (x - mu) / v,
                 c(-50, 50), tol = 1e-13)$root
    step <- 1 / sqrt(1/v + n * exp(b))
    base <- l(b)
    I <- vapply(0:2, function(j) {
        fun <- function(u) u^j * exp(l(b + step * u) - base)
        integrate(fun, -Inf, 0, rel.tol = 1e-11)$value +
            integrate(fun, 0, Inf, rel.tol = 1e-11)$value
    }, numeric(1))
    c(b + step * I[2] / I[1],
      step^2 * (I[3] / I[1] - (I[2] / I[1])^2),
      log(step * I[1]) + base)
}

check_spike <- function(it, expected_order) {
    z <- job$z[it, ]
    k <- z[station]
    members <- which(z == k)
    n <- length(members)
    d <- job$d[it, k]
    a <- job$snap[[as.character(it)]]
    S <- colSums(Y[members, , drop = FALSE])
    stopifnot(k == expected_order, identical(members, c(9L,14L,17L,28L,51L,76L)), panel$sites$name[station] == "Millennium Park",
              tail(colnames(Y), 1L) == "2026-06-10 19:00:00")
    cat("Sweep", it, "order", k, "discount", d, "\n")
    p <- k + 1L
    idx <- seq_len(p)
    C <- diag(c(1, rep(0.5, k)))
    P <- diag(c(diag(C), rep(0.2^2, 6L)))
    m <- c(m0, rep(0, p + 5L))
    ref <- matrix(NA_real_, h, 6L,
                  dimnames = list(tail(colnames(Y), h),
                                  c("mu", "v", "rate", "logp", "W_contrib", "total")))
    for (t in seq_len(train + h)) {
        j <- t + 24L
        f <- c(1, log1p(S[j - seq_len(k)] / n))
        phase <- 2 * pi / 24 * (t - 1) * (1:3)
        F <- c(f, rbind(cos(phase), sin(phase)))
        delta <- d + (1 - d) * 2^(-inv_tri(drop(f %*% C %*% f)))
        W <- C * (1 / delta - 1)
        P[idx, idx] <- P[idx, idx] + W
        mu <- sum(m * F)
        v <- drop(F %*% P %*% F) + 0.01
        gain <- drop(P %*% F) / v
        if (t <= train) {
            tilted <- c(a[t, k], 0)
        } else {
            ref[t - train, ] <- c(mu, v, exp(mu + 0.5 * v),
                                  tilt_R(mu, v, Y[station, j], 1)[3],
                                  drop(f %*% W %*% f), S[j])
            if (t == train + h) {
                cat("Contributions to predictive log rate before the observation\n")
                print(setNames(c(m[idx] * f, sum((m * F)[-idx])),
                               c("intercept", paste0("lag", 1:k), "season")))
                break
            }
            tilted <- tilt_R(mu, v, S[j], n)
        }
        # Conditional Gaussian state given the log rate, then total variance.
        m <- m + gain * (tilted[1] - mu)
        P <- P + tcrossprod(gain) * (tilted[2] - v)
        C <- C / delta
        if (S[j] > 0) {
            V <- drop(f %*% C %*% f)
            b <- drop(C %*% f) / V
            C <- C + tcrossprod(b) * (trigamma(inv_tri(V) + S[j]) - V)
        }
    }
    print(tail(ref, 6))
    for (nodes in c(61L, 121L)) {
        out <- future_rates(Y, train, z, job$d[it, ], a, m0, quadrature(nodes))
        cpp <- cbind(out$mu[k, ], out$v[k, ], out$pred[station, ], out$logp[station, ])
        diff <- apply(abs(ref[, 1:4] - cpp), 2, max)
        cat("Maximum absolute errors for", nodes, "nodes\n")
        print(diff)
        stopifnot(all(diff[c("mu", "v", "logp")] < 1e-6), diff["rate"] < 1e-4)
    }
}

check_spike(3500L, 8L)
# The largest conditional mean in this chain is in sweep 2930.
check_spike(2930L, 6L)
