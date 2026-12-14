# The same indexing is used at initialization and for each candidate group.
.gmde_urban_design <- function(total, n, times, k, first_lag) {
    lags <- seq_len(k) - 1L + first_lag
    stopifnot(times[1L] > max(lags))
    level <- if (n > 0L) log1p(total / n) else numeric(length(total))
    cbind(1, matrix(level[outer(times, lags, "-")], nrow=length(times), ncol=k))
}

# Historical inputs omit first_lag. The lag-only model specifies first_lag=1.
.gmde_urban_contexts <- function(input, labels, cfg) {
    K <- cfg$K
    history <- input$history
    times <- ncol(history) + seq_len(ncol(input$Y))
    first_lag <- if (is.null(cfg$first_lag)) 0L else cfg$first_lag
    stopifnot(length(first_lag) == 1L, first_lag %in% 0:1,
              ncol(history) >= K - 1L + first_lag)
    totals <- .gmde_sufficient(cbind(history, input$Y), labels, K)
    lapply(seq_len(K), function(k) {
        F <- .gmde_urban_design(totals$S[k, ], totals$N[k], times, k, first_lag)
        p <- k + 1L
        cfg$initial_mean <- c(log(mean(input$Y)), numeric(k))
        cfg$initial_covariance <- diag(c(1, rep(.5, k)))
        list(Y=input$Y, F=F, p=p, n=nrow(input$Y), T=ncol(input$Y),
             G=diag(p), config=cfg)
    })
}

.gmde_urban_eta <- function(paths, contexts) {
    vapply(seq_along(paths), function(k)
        rowSums(contexts[[k]]$F * paths[[k]][-1L, , drop=FALSE]),
        numeric(contexts[[1]]$T))
}

.gmde_urban_range_center <- function(input, cfg) {
    edges <- upper.tri(input$adjacency) & input$adjacency == 1
    ref <- .gmde_dynamic_spectrum(input, "Exp-W", 1, cfg$nu, cfg$tau, 0)
    difference <- function(u) {
        spec <- .gmde_dynamic_spectral_weights(ref, u)
        cov <- tcrossprod(sweep(spec$vectors, 2L, sqrt(spec$variance), "*"))
        median(cov2cor(cov)[edges]) - .5
    }
    u <- uniroot(difference, c(-4, 4), tol=1e-10)$root
    stopifnot(abs(difference(u)) < 1e-8)
    u
}

.gmde_urban_truncated_discount <- function(n, cfg) {
    bounds <- cfg$discount_bounds ^ cfg$discount_prior[1]
    stopifnot(cfg$discount_prior[2] == 1)
    (bounds[1] + runif(n) * diff(bounds)) ^ (1 / cfg$discount_prior[1])
}

.gmde_urban_initialize <- function(input, cfg, labels, contexts) {
    state <- .gmde_sufficient(input$Y, labels, cfg$K)
    state$Z <- labels
    state$d <- .gmde_urban_truncated_discount(cfg$K, cfg)
    state$guides <- state$theta <- vector("list", cfg$K)
    for (k in seq_len(cfg$K)) {
        cx <- contexts[[k]]
        guide <- .gmde_dynamic_guide(state$S[k, ], state$N[k], state$d[k], cx)
        state$guides[[k]] <- guide
        if (state$N[k] > 0L) {
            path <- matrix(0, cx$T + 1L, cx$p)
            path[, 1L] <- mean(log((state$S[k, ] + .5) / state$N[k]))
            state$theta[[k]] <- path
        } else state$theta[[k]] <- .gmde_dynamic_prior_path(guide, cx)
    }
    state$u <- cfg$u0 + cfg$initial_log_range_offset
    state$h <- cfg$initial_h
    state$spec <- .gmde_dynamic_spectrum(input, "Exp-W", state$h, cfg$nu, cfg$tau, state$u)
    state$field <- state$spec$vectors %*% (sqrt(state$spec$variance) *
        matrix(rnorm(nrow(input$Y) * cfg$K), nrow(input$Y), cfg$K))
    state
}

.gmde_urban_sweep <- function(input, state, contexts, graph_step) {
    cfg <- contexts[[1]]$config
    Y <- input$Y
    K <- cfg$K
    # The guides entering step one must correspond to this scan's fixed design.
    state$guides <- lapply(seq_len(K), function(k)
        .gmde_dynamic_guide(state$S[k, ], state$N[k], state$d[k], contexts[[k]]))
    field <- .gmde_dynamic_ess(state$field, state$Z, state$spec, cfg$ess_limit)
    state$field <- field$field
    emission <- .gmde_poisson_emission_cpp(Y, .gmde_urban_eta(state$theta, contexts))
    prob <- exp(.gmde_log_softmax(emission + state$field))
    moves <- data.frame(site_id=input$ids, before=state$Z, proposal=state$Z,
                        log_ratio=NA_real_, moved=FALSE)
    for (i in seq_len(nrow(Y))) {
        a <- state$Z[i]
        b <- sample.int(K, 1L, prob=prob[i, ])
        moves$proposal[i] <- b
        if (a == b) next
        trial <- .gmde_selector_allocation(i, a, b, state, Y, contexts)
        stopifnot(is.finite(trial$ratio))
        moves$log_ratio[i] <- trial$ratio
        if (log(runif(1)) < min(0, trial$ratio)) {
            state$Z[i] <- b
            state$N[c(a,b)] <- state$N[c(a,b)] + c(-1L,1L)
            state$S[a, ] <- trial$Sa
            state$S[b, ] <- trial$Sb
            state$guides[[a]] <- trial$ga
            state$guides[[b]] <- trial$gb
            moves$moved[i] <- TRUE
        }
    }
    occupied <- which(state$N > 0L)
    empty <- which(state$N == 0L)
    d_accepted <- theta_accepted <- rep(NA, K)
    for (k in occupied) {
        proposal <- plogis(qlogis(state$d[k]) + cfg$discount_step * rnorm(1))
        d_accepted[k] <- FALSE
        if (proposal <= cfg$discount_bounds[1] || proposal >= cfg$discount_bounds[2]) next
        trial <- .gmde_dynamic_discount_candidate(state$theta[[k]], state$S[k, ],
            state$N[k], state$d[k], proposal, state$guides[[k]], contexts[[k]])
        stopifnot(is.finite(trial$ratio))
        if (log(runif(1)) < min(0, trial$ratio)) {
            state$d[k] <- proposal
            state$guides[[k]] <- trial$guide
            d_accepted[k] <- TRUE
        }
    }
    for (k in empty) {
        state$d[k] <- .gmde_urban_truncated_discount(1L, cfg)
        state$guides[[k]] <- .gmde_dynamic_guide(state$S[k, ], 0L, state$d[k], contexts[[k]])
    }
    graph <- graph_step(state, 1L)
    state <- graph$state
    for (k in empty)
        state$theta[[k]] <- .gmde_dynamic_prior_path(state$guides[[k]], contexts[[k]])
    for (k in occupied) {
        path <- .gmde_dynamic_state(state$theta[[k]], state$S[k, ], state$N[k],
                                    state$guides[[k]], contexts[[k]])
        state$theta[[k]] <- path$theta
        theta_accepted[k] <- as.logical(path$accepted)
    }
    list(state=state, moves=moves, field_evaluations=field$evaluations,
         graph_diagnostic=graph$diagnostic, graph_accepted=graph$accepted,
         discount_accepted=d_accepted, path_accepted=theta_accepted)
}
