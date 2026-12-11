# Graph-free MoDE for the original urban fixed-within-sweep design.
# Mechanical adaptation of gmde-urban-sweep.R at 163fd95. Expert initialization,
# label MH correction, discount and path updates retain the original equations.
# The graph field is replaced by ONE global Dirichlet probability vector.
# No roads, coordinates or true labels are accessed here.
.gmde_urban_mode_weights <- function(N, alpha) {
    stopifnot(length(alpha)==1L, is.finite(alpha), alpha>0,
              all(is.finite(N)), all(N>=0), all(N==round(N)))
    weights <- rgamma(length(N), shape=N+alpha, rate=1)
    stopifnot(all(is.finite(weights)), all(weights>0))
    weights / sum(weights)
}

.gmde_urban_mode_probability <- function(emission, weights) {
    stopifnot(ncol(emission)==length(weights), all(is.finite(weights)),
              all(weights>0), abs(sum(weights)-1)<1e-12)
    exp(.gmde_log_softmax(sweep(emission,2L,log(weights),"+")))
}

.gmde_urban_mode_initialize <- function(input, cfg, labels, contexts) {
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
    state$pi <- rep(1 / cfg$K, cfg$K)
    state
}

.gmde_urban_mode_sweep <- function(input, state, contexts) {
    cfg <- contexts[[1]]$config
    Y <- input$Y
    K <- cfg$K
    # The guides entering step one must correspond to this scan's fixed design.
    state$guides <- lapply(seq_len(K), function(k)
        .gmde_dynamic_guide(state$S[k, ], state$N[k], state$d[k], contexts[[k]]))
    state$pi <- .gmde_urban_mode_weights(state$N, cfg$dirichlet_alpha)
    emission <- .gmde_poisson_emission_cpp(Y, .gmde_urban_eta(state$theta, contexts))
    prob <- .gmde_urban_mode_probability(emission, state$pi)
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
    for (k in empty)
        state$theta[[k]] <- .gmde_dynamic_prior_path(state$guides[[k]], contexts[[k]])
    for (k in occupied) {
        path <- .gmde_dynamic_state(state$theta[[k]], state$S[k, ], state$N[k],
                                    state$guides[[k]], contexts[[k]])
        state$theta[[k]] <- path$theta
        theta_accepted[k] <- as.logical(path$accepted)
    }
    list(state=state, moves=moves,
         discount_accepted=d_accepted, path_accepted=theta_accepted)
}
