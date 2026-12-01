.gls_valid_scale_variance <- function(scale) {
    v <- scale^2
    is.finite(v) && v > 0 && is.finite(1 / v)
}

# atan(tau/prior_scale) is uniform under the half-Cauchy. Both global moves
# slice on this bounded interval. A NULL result retains the current state.
.gls_global_scale_slice <- function(v, prior_scale, log_likelihood) {
    tau <- sqrt(v)
    angle <- atan(tau / prior_scale)
    lower <- 0
    upper <- pi / 2
    if (angle <= lower || angle >= upper) return(NULL)
    current <- log_likelihood(1)
    if (!is.finite(current)) stop("Nonfinite log likelihood at the current global scale.")
    level <- current - rexp(1L)
    repeat {
        candidate <- runif(1L, lower, upper)
        # At machine precision the open bracket may have no interior point.
        if (candidate == angle || candidate <= lower || candidate >= upper) return(NULL)
        new_tau <- prior_scale * tan(candidate)
        ratio <- new_tau / tau
        if (is.finite(ratio) && ratio > 0 && .gls_valid_scale_variance(new_tau) &&
            is.finite(1/new_tau^2 + 1/prior_scale^2)) {
            score <- log_likelihood(ratio)
            if (is.finite(score) && score >= level)
                return(list(v = new_tau^2, ratio = ratio))
        }
        if (candidate < angle) lower <- candidate else upper <- candidate
    }
}

# With B/tau and L/tau fixed, their Gaussian priors and the change of
# variables cancel, leaving the count likelihood and the reference density.
.gls_noncentered_global_scale <- function(Y, RNB, log_RNB, baseline, offset,
                                          H, beta, discount, ref, v, prior_scale, cfg) {
    static <- offset - baseline
    network <- static + network_contribution(H, beta)
    base <- baseline - log_RNB
    total <- Y + RNB
    log_count <- function(ratio) {
        z <- base + ratio * network
        sum(Y * z - total * softplus(z))
    }
    unchanged <- list(v = v, ratio = 1, H = H, offset = offset, ref = ref, accepted = 0L)
    proposal <- .gls_global_scale_slice(v, prior_scale, log_count)
    if (is.null(proposal)) return(unchanged)
    ratio <- proposal$ratio
    new_H <- H * ratio
    new_offset <- baseline + static * ratio
    # The reversible slice above integrates out PG and scale auxiliaries.
    # Correct for the coefficient-dependent density of the fixed factor path.
    correction <- accept_reference(Y, new_H, new_offset, beta, discount, ref, cfg)
    if (correction$accepted)
        return(list(v = proposal$v, ratio = ratio, H = new_H, offset = new_offset,
                    ref = correction$ref, accepted = 1L))
    unchanged
}
