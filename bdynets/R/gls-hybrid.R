# Partial transport at fixed z = lambda - c / psi. Here g includes tau,
# u = psi^2 and lambda = g * psi. Use the stable positive quadratic root.
.gls_hybrid_map <- function(g, u, next_g, c0 = 0.08) {
    psi <- sqrt(u)
    lambda <- g * psi
    z <- lambda - c0 / psi
    h <- sqrt(z^2 + 4 * c0 * next_g)
    next_lambda <- ifelse(z >= 0, (h + z) / 2, 2 * c0 * next_g / (h - z))
    # dz / d log(psi) = lambda + c / psi. Standardized Gaussian
    # coefficients stay fixed, so their densities and Jacobians cancel.
    list(u = (next_lambda / next_g)^2, ratio = next_lambda / lambda,
         log_jac = sum(log((lambda + c0 / psi) / h)))
}

.gls_hybrid_loglik <- function(Y, RNB, offset, H, beta, ref) {
    x <- offset + network_contribution(H, beta) - log(RNB)
    sum(Y * x - (Y + RNB) * softplus(x)) + factor_log_density(beta, ref)
}

# End-of-sweep transition. PG and half-Cauchy auxiliaries are integrated
# out here. The caller restores the scale auxiliaries before their next use.
.gls_hybrid <- function(Y, RNB, X, pairs, ids, B, L, H, offset, beta, discount,
                        ref, v, u, affinity_sq, tau_prior_scale, cfg,
                        features = NULL, chi = NULL) {
    free_tau <- is.null(cfg$fixed_tau)
    learn <- !is.null(features)
    accepted <- c(tau = 0L, chi = 0L)
    log_hc <- function(x, scale = 1) log(x) - log1p((x / scale)^2)
    if (free_tau || learn)
        current <- .gls_hybrid_loglik(Y, RNB, offset, H, beta, ref)
    for (which_move in c(if (free_tau) "tau", if (learn) "chi")) {
        tau <- sqrt(v)
        new_tau <- tau
        new_chi <- chi
        new_affinity <- affinity_sq
        if (which_move == "tau") {
            new_tau <- tau * exp(rnorm(1L, 0, 0.24))
            if (!.gls_valid_scale_variance(new_tau)) next
            prior <- log_hc(new_tau, tau_prior_scale) - log_hc(tau, tau_prior_scale)
        } else {
            # Reflected symmetric walk on the positive graph coefficient.
            new_chi <- abs(chi + rnorm(length(chi), 0, 0.24))
            if (any(new_chi <= 0)) next
            g <- .gls_study_affinity_from_chi(features, new_chi, reject_invalid = TRUE)
            if (is.null(g)) next
            new_affinity <- g^2
            prior <- sum((cfg$chi_shape - 1) * log(new_chi / chi) -
                         cfg$chi_rate * (new_chi - chi))
        }
        map <- .gls_hybrid_map(tau * sqrt(affinity_sq), u, new_tau * sqrt(new_affinity))
        var_new <- new_tau^2 * map$u * new_affinity
        if (any(!is.finite(var_new) | var_new <= 0) || !is.finite(map$log_jac)) next
        log_ratio <- prior + sum(log_hc(sqrt(map$u)) - log_hc(sqrt(u))) + map$log_jac
        new_B <- B * map$ratio
        new_L <- L * map$ratio
        new_H <- build_network_array(X, pairs, new_L, ncol(L), ncol(Y))
        new_offset <- offset + static_network(X, pairs, new_B - B, k = ncol(Y))
        new_ref <- tryCatch(reference_path(Y, new_H, new_offset, discount, cfg),
                            error = function(e) NULL)
        if (is.null(new_ref)) next
        candidate <- .gls_hybrid_loglik(Y, RNB, new_offset, new_H, beta, new_ref)
        if (isTRUE(log(runif(1L)) < log_ratio + candidate - current)) {
            v <- new_tau^2
            chi <- new_chi
            affinity_sq <- new_affinity
            u <- map$u
            B <- new_B
            L <- new_L
            H <- new_H
            offset <- new_offset
            ref <- new_ref
            current <- candidate
            accepted[which_move] <- 1L
        }
    }
    out <- .gls_refresh_local(Y, RNB, X, pairs, ids, B, L, H, offset,
                              beta, discount, ref, v, u, affinity_sq, cfg)
    out$v <- v
    out$chi <- chi
    out$affinity_sq <- affinity_sq
    out$accepted <- accepted
    out
}
