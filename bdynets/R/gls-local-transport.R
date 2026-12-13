# One target, given PG weights and the factor path. If P = R'R is the
# coefficient precision, b = R'^(-1) rhs and R theta - b is standard normal.
# lp includes the marginal Gaussian likelihood and half-Cauchy density in
# log(u) coordinates, u being the squared local scale.
.gls_local_system <- function(gram, rhs, u, v, affinity_sq, loading_scale) {
    p <- 1 / (u * v * affinity_sq)
    penalty <- c(p, p / loading_scale^2)
    if (any(!is.finite(penalty) | penalty <= 0)) return(NULL)
    R <- tryCatch(chol(gram + diag(penalty)), error = function(e) NULL)
    if (is.null(R)) return(NULL)
    b <- forwardsolve(t(R), rhs)
    lp <- sum(.5 * log(u) - log1p(u)) + .5 * sum(log(penalty)) -
        sum(log(diag(R))) + .5 * sum(b^2)
    if (!is.finite(lp)) return(NULL)
    list(R = R, b = b, lp = lp)
}

.gls_transport_target <- function(design, weight, response, coef, u, v, affinity_sq, loading_scale) {
    gram <- crossprod(design, design * weight)
    rhs <- crossprod(design, weight * response)
    system_at <- function(scales) .gls_local_system(gram, rhs, scales, v, affinity_sq, loading_scale)
    current <- system_at(u)
    if (is.null(current)) stop("Invalid local transport precision at the current scales.")
    noise <- current$R %*% coef - current$b
    # Uniform permutations and their reversals are equally probable. The
    # composite proposal is reversible before the shared path correction.
    for (j in sample.int(length(u))) {
        candidate <- u
        candidate[j] <- u[j] * exp(rnorm(1L, 0, 2.5))
        proposed <- system_at(candidate)
        if (!is.null(proposed) && log(runif(1L)) < proposed$lp - current$lp) {
            u <- candidate
            current <- proposed
        }
    }
    list(coef = backsolve(current$R, noise + current$b), u = u)
}

# At fixed total edge variances, no coefficient or likelihood terms change.
# Work in log(v), log(u) coordinates where the changes in local scales are
# translations. The caller restores the half-Cauchy auxiliaries afterwards.
.gls_rebalance_scales <- function(z, tau_prior_scale, cfg, features) {
    log_local <- function(u) sum(.5 * log(u) - log1p(u))
    log_tau <- function(v) .5 * log(v) - log1p(v / tau_prior_scale^2)
    log_graph <- function(x) sum((cfg$chi_shape - 1) * log(x) - cfg$chi_rate * x)
    total <- z$v * z$affinity_sq * z$u
    for (iter in seq_len(5L)) {
        if (is.null(cfg$fixed_tau)) {
            v <- z$v * exp(2 * rnorm(1L, 0, .4))
            u <- total / (v * z$affinity_sq)
            ratio <- log_tau(v) - log_tau(z$v) + log_local(u) - log_local(z$u)
            if (is.finite(ratio) && log(runif(1L)) < ratio) {
                z$v <- v
                z$u <- u
            }
        }
        if (is.null(features)) next
        chi <- abs(z$chi + rnorm(length(z$chi), 0, .35))
        if (any(chi <= 0)) next
        g <- .gls_study_affinity_from_chi(features, chi, reject_invalid = TRUE)
        if (is.null(g)) next
        u <- total / (z$v * g^2)
        ratio <- log_graph(chi) - log_graph(z$chi) + log_local(u) - log_local(z$u)
        if (is.finite(ratio) && log(runif(1L)) < ratio) {
            z$chi <- chi
            z$affinity_sq <- g^2
            z$u <- u
        }
    }
    z
}

.gls_local_transport <- function(z, Y, RNB, X, pairs, ids, beta, discount,
                                 tau_prior_scale, cfg, features) {
    # The preceding hybrid update marginalized PG weights, so redraw them
    # before using the augmented likelihood. Only rank one is supported.
    eta <- z$offset + z$H[, , 1L] * c(beta)
    w <- matrix(BayesLogit::rpg(length(Y), h = c(Y + RNB), z = c(eta - log(RNB))), nrow(Y))
    w <- pmax(w, 1e-10)
    y <- log(RNB) + (Y - RNB) / (2 * w)
    targets <- as.integer(names(ids))
    # Disjoint target proposals are independent conditional on the current
    # path. Correct each group against the most recently accepted reference.
    size <- max(4L, cfg$static_target_block_size)
    B <- z$B
    L <- z$L
    u <- z$u
    next_H <- z$H
    next_offset <- z$offset
    for (i in targets) {
        j <- ids[[as.character(i)]]
        m <- seq_along(j)
        V <- X[, pairs$source[j], drop = FALSE]
        fit <- .gls_transport_target(cbind(V, V * c(beta)), w[, i],
            y[, i] - z$offset[, i] + V %*% z$B[j], c(z$B[j], z$L[j, 1L]),
            z$u[j], z$v, z$affinity_sq[j], cfg$dynamic_loading_scale)
        u[j] <- fit$u
        B[j] <- fit$coef[m]
        L[j, 1L] <- fit$coef[length(j) + m]
        next_offset[, i] <- z$offset[, i] + V %*% (B[j] - z$B[j])
        next_H[, i, 1L] <- V %*% L[j, 1L]
    }
    for (idx in split(targets, ceiling(seq_along(targets) / size))) {
        H <- z$H
        offset <- z$offset
        H[, idx, 1L] <- next_H[, idx, 1L]
        offset[, idx] <- next_offset[, idx]
        ac <- accept_reference(Y, H, offset, beta, discount, z$ref, cfg)
        if (ac$accepted) {
            j <- unlist(ids[as.character(idx)], use.names = FALSE)
            z$B[j] <- B[j]; z$L[j, 1L] <- L[j, 1L]; z$u[j] <- u[j]
            z$offset <- offset; z$H <- H; z$ref <- ac$ref
        }
    }
    .gls_rebalance_scales(z, tau_prior_scale, cfg, features)
}
