# A fixed level selector with identity evolution in each expert's own dimension.
# The discount-guide and path kernels are those of the registered dynamic model.
.gmde_selector_contexts <- function(input, config, dims) {
    stopifnot(length(dims) == config$K, all(dims >= 2L),
              all(dims == as.integer(dims)), length(config$initial_mean) == 3L,
              identical(unname(config$initial_mean[-1]), c(0, 0)),
              all(config$initial_covariance == diag(c(1, 0.5, 0.5))))
    lapply(dims, function(p) {
        selector <- matrix(c(1, numeric(p - 1L)), nrow = 1L)
        input$Fmat <- gmde_expand_expert_design(selector, ncol(input$Y))
        config$initial_mean <- c(config$initial_mean[1], numeric(p - 1L))
        config$initial_covariance <- diag(c(1, rep(0.5, p - 1L)))
        ctx <- .gmde_dynamic_config(input, config)
        stopifnot(all(ctx$G == diag(p)))
        ctx
    })
}

.gmde_selector_empty_path <- function(guide, ctx) {
    p <- ctx$p
    W <- guide$innovation_covariance
    slices <- matrix(W, nrow = p * p)
    diagonal <- seq.int(1L, p * p, by = p + 1L)
    stopifnot(all(slices[-diagonal, , drop = FALSE] == 0))
    variances <- rbind(diag(ctx$config$initial_covariance),
                       t(slices[diagonal, , drop = FALSE]))
    steps <- sqrt(variances) * matrix(rnorm(length(variances)), ncol = p)
    steps[1L, ] <- steps[1L, ] + ctx$config$initial_mean
    apply(steps, 2L, cumsum)
}

.gmde_selector_allocation <- function(i, a, b, state, Y, contexts) {
    Sa <- state$S[a, ] - Y[i, ]
    Sb <- state$S[b, ] + Y[i, ]
    candidate <- function(k, totals, size) {
        ctx <- contexts[[k]]
        guide <- .gmde_dynamic_guide(totals, size, state$d[k], ctx)
        log_density <- function(g)
            gmde_transition_log_density(state$theta[[k]], ctx$G, g$innovation_covariance)
        list(guide = guide, change = log_density(guide) - log_density(state$guides[[k]]))
    }
    from <- candidate(a, Sa, state$N[a] - 1L)
    to <- candidate(b, Sb, state$N[b] + 1L)
    list(Sa = Sa, Sb = Sb, ga = from$guide, gb = to$guide, ratio = from$change + to$change)
}
