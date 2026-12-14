# Conditional on paths, discounts and gate. For the lag-only model, every
# assignment determines its own regressors, Poisson rates and innovations.
.gmde_urban_fullscore_density <- function(sums,n,path,F,d,c) {
    .Call("urban_fullscore_transition",as.numeric(sums),as.integer(n),path,F,d,c)
}
.gmde_urban_fullscore_lse <- function(x) {
    stopifnot(length(x)>0L,all(is.finite(x)))
    top <- max(x)
    top + log(sum(exp(x-top)))
}

.gmde_urban_fullscore_group <- function(total, n, path, d, ctx) {
    times <- length(total) - ctx$T + seq_len(ctx$T)
    S <- total[times]
    # Keep the original fixed-design convention only for the historical
    # contemporaneous model. Its counts cannot be treated as past data.
    F <- if (isTRUE(ctx$config$first_lag == 1L))
        .gmde_urban_design(total, n, times, ctx$p - 1L, 1L) else ctx$F
    D <- .gmde_urban_fullscore_density(S, n, path, F, d, ctx$config$adjustment)
    # The product of individual Poisson likelihoods, up to factorials
    # constant across assignments. An empty group still contributes D.
    likelihood <- 0
    if (n > 0L) {
        eta <- rowSums(F * path[-1L, , drop=FALSE])
        likelihood <- sum(S * eta - n * exp(eta))
    }
    list(total=total, N=n, S=S, F=F, B=likelihood + D, ell=likelihood, D=D)
}

.gmde_urban_fullscore_start <- function(input, state, contexts) {
    K <- length(contexts)
    all_y <- cbind(input$history, input$Y)
    totals <- .gmde_sufficient(all_y, state$Z, K)
    times <- ncol(input$history) + seq_len(ncol(input$Y))
    stopifnot(K >= 2L, length(state$Z) == nrow(all_y), sum(totals$N) == nrow(all_y),
              length(state$N) == K, all(totals$N == state$N),
              identical(dim(state$S), c(K, ncol(input$Y))),
              all(totals$S[,times,drop=FALSE] == state$S))
    B <- ell <- D <- numeric(K)
    for (k in seq_len(K)) {
        g <- .gmde_urban_fullscore_group(totals$S[k,], state$N[k], state$theta[[k]],
                                        state$d[k], contexts[[k]])
        contexts[[k]]$F <- g$F
        B[k] <- g$B
        ell[k] <- g$ell
        D[k] <- g$D
        state$guides[[k]] <- .gmde_dynamic_guide(g$S, g$N, state$d[k], contexts[[k]])
    }
    stopifnot(all(is.finite(B)))
    list(state=state, contexts=contexts, all_y=all_y, totals=totals$S, B=B, ell=ell, D=D)
}

.gmde_urban_fullscore_site <- function(scan, i, gate, choose=sample.int, uniform=runif) {
    state <- scan$state
    a <- state$Z[i]
    other <- setdiff(seq_along(scan$B), a)
    # Score the common removal once and one addition per destination.
    candidate <- function(k, sign) {
        .gmde_urban_fullscore_group(scan$totals[k,] + sign * scan$all_y[i,],
            state$N[k] + sign, state$theta[[k]], state$d[k], scan$contexts[[k]])
    }
    removed <- candidate(a, -1L)
    added <- lapply(other, candidate, sign=1L)
    H <- gate
    H[other] <- H[other] + (removed$B - scan$B[a]) +
        (vapply(added, function(g) g$B, numeric(1)) - scan$B[other])
    stopifnot(all(is.finite(H)))
    # Holding Z[-i] fixed gives the same candidate set in reverse, up to a
    # common offset. Normalize each proposal after excluding its origin.
    forward <- .gmde_urban_fullscore_lse(H[other])
    q <- exp(H[other] - max(H[other]))
    q <- q / sum(q)
    j <- choose(length(other), 1L, prob=q)
    b <- other[j]
    reverse <- .gmde_urban_fullscore_lse(H[-b])
    ratio <- forward - reverse
    logu <- log(uniform(1L))
    accept <- logu < min(0, ratio)
    # Passive recording after the decision, using the pre-move cache. Keep
    # all destinations so evaluation can identify splits without feeding
    # generating classes to the sampler. The current slot has zero change.
    parts <- matrix(0, length(H), 5L)
    parts[other,] <- cbind(gate[other]-gate[a], removed$ell-scan$ell[a],
        vapply(added, function(g) g$ell, numeric(1))-scan$ell[other],
        removed$D-scan$D[a], vapply(added, function(g) g$D, numeric(1))-scan$D[other])
    move <- list(proposal=b, log_ratio=ratio, log_target_delta=H[b]-H[a],
                 log_q_forward=H[b]-forward, log_q_reverse=H[a]-reverse,
                 log_u=logu, moved=accept)
    if (accept) {
        state$Z[i] <- b
        for (k in c(a,b)) {
            g <- if (k == a) removed else added[[j]]
            state$N[k] <- g$N
            state$S[k,] <- g$S
            scan$totals[k,] <- g$total
            scan$contexts[[k]]$F <- g$F
            scan$B[k] <- g$B
            scan$ell[k] <- g$ell
            scan$D[k] <- g$D
            state$guides[[k]] <- .gmde_dynamic_guide(g$S, g$N, state$d[k], scan$contexts[[k]])
        }
        scan$state <- state
    }
    list(scan=scan, move=move, parts=parts)
}

.gmde_urban_fullscore_allocation <- function(input, state, contexts, gate) {
    stopifnot(identical(dim(gate), c(nrow(input$Y), length(contexts))))
    scan <- .gmde_urban_fullscore_start(input, state, contexts)
    parts <- array(0, c(nrow(input$Y),length(contexts),5L),
                   dimnames=list(NULL,NULL,c("gate","ell_from","ell_to","D_from","D_to")))
    moves <- data.frame(site_id=input$ids, before=state$Z, proposal=state$Z,
        log_ratio=NA_real_, log_target_delta=NA_real_, log_q_forward=NA_real_,
        log_q_reverse=NA_real_, log_u=NA_real_, moved=FALSE)
    for (i in seq_len(nrow(input$Y))) {
        step <- .gmde_urban_fullscore_site(scan, i, gate[i,])
        scan <- step$scan
        moves[i, names(step$move)] <- step$move
        parts[i,,] <- step$parts
    }
    attr(moves,"score_changes") <- parts
    list(state=scan$state, contexts=scan$contexts, moves=moves)
}

.gmde_urban_fullscore_sweep <- function(input,state,contexts,model,graph_step=NULL,joint=FALSE) {
    stopifnot(model %in% c("graph","mode"))
    cfg <- contexts[[1]]$config;K <- cfg$K
    stopifnot(K==10L,all(vapply(seq_len(K),function(k)
        all(contexts[[k]]$G==diag(k+1L)) &&
        all(contexts[[k]]$config$initial_covariance==diag(c(1,rep(.5,k)))),logical(1))))
    if (model=="graph") {
        field <- .gmde_dynamic_ess(state$field,state$Z,state$spec,cfg$ess_limit)
        state$field <- field$field;gate <- state$field
    } else {
        state$pi <- .gmde_urban_mode_weights(state$N,cfg$dirichlet_alpha)
        gate <- matrix(rep(log(state$pi),each=nrow(input$Y)),nrow(input$Y),K)
    }
    allocation <- if (joint) {
        .gmde_transport_allocation(input,state,contexts,model,sample.int,runif,"block")
    } else .gmde_urban_fullscore_allocation(input,state,contexts,gate)
    state <- allocation$state
    contexts <- allocation$contexts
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
    if (model == "graph") {
        graph <- graph_step(state, 1L)
        state <- graph$state
    }
    for (k in empty)
        state$theta[[k]] <- .gmde_dynamic_prior_path(state$guides[[k]], contexts[[k]])
    for (k in occupied) {
        path <- .gmde_dynamic_state(state$theta[[k]], state$S[k, ], state$N[k],
                                    state$guides[[k]], contexts[[k]])
        state$theta[[k]] <- path$theta
        theta_accepted[k] <- as.logical(path$accepted)
    }
    list(state=state, contexts=contexts, moves=allocation$moves,
         field_evaluations=if(model=="graph") field$evaluations else NULL,
         graph_diagnostic=if(model=="graph") graph$diagnostic else NULL,
         graph_accepted=if(model=="graph") graph$accepted else NULL,
         discount_accepted=d_accepted, path_accepted=theta_accepted)
}
