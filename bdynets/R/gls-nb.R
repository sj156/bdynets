# Slice update on log(size), marginal over the previous PG variables. Keep the
# gamma normalisation in dnbinom because it depends on the proposed size.
.gls_log_size_step <- function(z, y, mu, prior, width = 0.06) {
    logp <- function(a) {
        size <- exp(a)
        if (!is.finite(size) || size == 0) return(-Inf)
        sum(stats::dnbinom(y, size = size, mu = mu, log = TRUE)) +
            stats::dnorm(a, log(prior[["median"]]), prior[["log_sd"]], log = TRUE)
    }
    h <- logp(z) - stats::rexp(1L)
    if (!is.finite(h)) stop("Non-finite NB size log density.")
    left <- z - width * stats::runif(1L)
    right <- left + width
    while (logp(left) > h) left <- left - width
    while (logp(right) > h) right <- right + width
    repeat {
        a <- stats::runif(1L, left, right)
        if (logp(a) >= h) return(a)
        if (a < z) left <- a else right <- a
    }
}

# Invert the posterior mixture CDF, pairing each intensity column with its
# own size. Bound the working set when scoring the 184-detector panel.
.gls_nb_intervals <- function(mu, sizes, probs) {
    limits <- matrix(0, nrow(mu), 2L)
    for (first in seq.int(1L, nrow(mu), by = 512L)) {
        rows <- first:min(first + 511L, nrow(mu))
        x <- mu[rows, , drop = FALSE]
        n <- nrow(x)
        r <- rep(sizes, each = n)
        cdf <- function(q) rowMeans(matrix(stats::pnbinom(q, size = r, mu = x), n))
        avg <- rowMeans(x)
        variance <- avg + rowMeans(x^2 * (1 + 1/r)) - avg^2
        upper <- ceiling(avg + 8 * sqrt(pmax(variance, 0)) + 1)
        repeat {
            short <- cdf(upper) < probs[2L]
            if (!any(short)) break
            upper[short] <- 2 * upper[short] + 1
        }
        for (j in 1:2) {
            lo <- rep(-1, n)
            hi <- upper
            while (any(hi - lo > 1)) {
                mid <- floor((lo + hi) / 2)
                above <- cdf(mid) >= probs[j]
                hi[above] <- mid[above]
                lo[!above] <- mid[!above]
            }
            limits[rows, j] <- hi
        }
    }
    limits
}
