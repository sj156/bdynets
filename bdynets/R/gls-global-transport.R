# A PG likelihood is Gaussian in each target's static effects and loadings.
# SVD of its variance-standardized design separates its identified directions
# from its null space, including when there are more effects than observations.
.gls_global_transport_block <- function(design, y, omega, coefficient, prior_sd) {
    sw <- sqrt(omega)
    weighted <- sweep(design * sw, 2L, prior_sd, "*")
    f <- tryCatch(svd(weighted), error = function(e) {
        if (!all(is.finite(weighted)) || !grepl("dgesdd", conditionMessage(e), fixed = TRUE))
            stop(e)
        # The transposed problem can converge when the original SVD fails.
        # Its right and left singular vectors exchange roles in the original.
        transposed <- svd(t(weighted))
        list(d = transposed$d, u = transposed$v, v = transposed$u)
    })
    response <- as.numeric(crossprod(f$u, sw * y))
    old <- coefficient / prior_sd
    proj <- as.numeric(crossprod(f$v, old))
    den <- 1 + f$d^2
    center <- f$d * response / den
    list(d = f$d, response = response, vectors = f$v, prior_sd = prior_sd,
         old = old, proj = proj, residual = (proj - center) * sqrt(den))
}

.gls_transport_coefficient <- function(block, ratio) {
    d <- ratio * block$d
    den <- 1 + d^2
    center <- ratio * d * block$response / den
    next_proj <- center + ratio * block$residual / sqrt(den)
    # The orthogonal complement has only its Gaussian prior, so it scales by ratio.
    value <- ratio * block$old + as.numeric(block$vectors %*% (next_proj - ratio * block$proj))
    value * block$prior_sd
}

.gls_transport_global_scale <- function(Y, X, pairs, ids, baseline, ystar, omega,
                                        B, L, H, offset, beta, discount, ref,
                                        v, u, affinity_sq, prior_scale, cfg) {
    k <- ncol(Y)
    r <- ncol(beta)
    design <- .gls_target_design_cache(X, matrix(numeric(), nrow(X), 0L), beta,
        pairs, ids, static = cfg$static_network)
    prior <- sqrt(v * u * affinity_sq)
    blocks <- lapply(ids, function(ii) {
        a <- pairs$target[ii[1L]]
        mat <- .gls_target_design(design, pairs$source[ii])[, -1L, drop = FALSE]
        coef <- c(if (cfg$static_network) B[ii], as.vector(t(L[ii, , drop = FALSE])))
        sd <- c(if (cfg$static_network) prior[ii], rep(prior[ii]*dynamic_scale(cfg), each = r))
        .gls_global_transport_block(mat, ystar[, a] - baseline[, a], omega[, a], coef, sd)
    })
    singular <- unlist(lapply(blocks, "[[", "d"), use.names = FALSE)
    response2 <- unlist(lapply(blocks, "[[", "response"), use.names = FALSE)^2
    # Marginal log likelihood up to additive constants. 'ratio' is new/old tau.
    log_marginal <- function(ratio) {
        strength <- (ratio * singular)^2
        -0.5 * sum(log1p(strength) + response2/(1 + strength))
    }
    unchanged <- list(v = v, B = B, L = L, H = H, offset = offset, ref = ref, accepted = 0L)
    proposal <- .gls_global_scale_slice(v, prior_scale, log_marginal)
    if (is.null(proposal)) return(unchanged)
    ratio <- proposal$ratio
    new_B <- B
    new_L <- L
    for (i in seq_along(blocks)) {
        ii <- ids[[i]]
        coef <- .gls_transport_coefficient(blocks[[i]], ratio)
        if (cfg$static_network) {
            new_B[ii] <- coef[seq_along(ii)]
            coef <- coef[-seq_along(ii)]
        }
        new_L[ii, ] <- matrix(coef, ncol = r, byrow = TRUE)
    }
    new_H <- build_network_array(X, pairs, new_L, r, k)
    new_offset <- baseline + static_network(X, pairs, new_B, k = k)
    correction <- accept_reference(Y, new_H, new_offset, beta, discount, ref, cfg)
    if (correction$accepted)
        return(list(v = proposal$v, B = new_B, L = new_L, H = new_H, offset = new_offset,
                    ref = correction$ref, accepted = 1L))
    unchanged
}
