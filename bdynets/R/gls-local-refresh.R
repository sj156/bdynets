# Given the factor path and global scale, the joint prior of one edge is
# lambda ~ half-Cauchy, (B,L) | lambda ~ independent normals. A prior
# independence proposal cancels both of these densities in the NB update.
.gls_local_draw <- function(n, tau_affinity, loading_scale, static_network) {
    local <- abs(rcauchy(n))
    sd <- tau_affinity * local
    list(u = local^2, B = if (static_network) rnorm(n, sd = sd) else numeric(n),
         L = rnorm(n, sd = sd * loading_scale))
}

.gls_refresh_local <- function(Y, RNB, X, pairs, ids, B, L, H, offset, beta,
                               discount, ref, v, u, affinity_sq, cfg) {
    targets <- as.integer(names(ids))
    n <- length(targets)
    initial <- list(B = B, L = L, H = H, offset = offset, u = u, ref = ref,
                    accepted_edges = 0L, accepted_block = 0L)
    log_R <- log(RNB[, targets, drop = FALSE])
    counts <- Y[, targets, drop = FALSE]
    sizes <- RNB[, targets, drop = FALSE]
    state <- as.numeric(beta)
    z <- offset[, targets, drop = FALSE] +
        matrix(H[, targets, 1L], nrow(X), n) * state - log_R
    accepted_edges <- 0L
    # Each round applies the same reversible random-scan transition to
    # each target. A fixed power of that product kernel remains reversible.
    n_rounds <- ceiling(sqrt(mean(lengths(ids))))
    for (i in seq_len(n_rounds)) {
        edge <- unname(vapply(ids, function(group) group[sample.int(length(group), 1L)], integer(1)))
        candidate <- .gls_local_draw(n, sqrt(v * affinity_sq[edge]),
                                     dynamic_scale(cfg), cfg$static_network)
        x <- X[, pairs$source[edge], drop = FALSE]
        dh <- sweep(x, 2L, candidate$L - L[edge, 1L], `*`)
        doffset <- sweep(x, 2L, candidate$B - B[edge], `*`)
        next_z <- z + doffset + dh * state
        # Stable at large positive or negative predictors.
        log_ratio <- colSums(counts * (softplus(-z) - softplus(-next_z)) +
                             sizes * (softplus(z) - softplus(next_z)))
        keep <- is.finite(candidate$u) & candidate$u > 0 &
            is.finite(log_ratio) & log(runif(n)) < log_ratio
        chosen <- edge[keep]
        if (length(chosen)) {
            columns <- targets[keep]
            B[chosen] <- candidate$B[keep]
            L[chosen, 1L] <- candidate$L[keep]
            u[chosen] <- candidate$u[keep]
            H[, columns, 1L] <- H[, columns, 1L] + dh[, keep]
            offset[, columns] <- offset[, columns] + doffset[, keep]
            z[, keep] <- next_z[, keep]
            accepted_edges <- accepted_edges + length(chosen)
        }
    }
    if (!accepted_edges) return(initial)
    # The inner move omits the reference-density factor shared by all
    # targets. This final acceptance restores it before updating auxiliaries.
    correction <- accept_reference(Y, H, offset, beta, discount, ref, cfg)
    if (!correction$accepted) return(initial)
    list(B = B, L = L, H = H, offset = offset, u = u, ref = correction$ref,
         accepted_edges = accepted_edges, accepted_block = 1L)
}
