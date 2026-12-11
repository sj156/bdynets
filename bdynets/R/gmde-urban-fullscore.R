# Complete-score, non-self MH. F and all paths are fixed for this label scan.
.gmde_urban_fullscore_density <- function(sums,n,path,F,d,c) {
    .Call("urban_fullscore_transition",as.numeric(sums),as.integer(n),path,F,d,c)
}
.gmde_urban_fullscore_lse <- function(x) {
    stopifnot(length(x)>0L,all(is.finite(x)))
    top <- max(x)
    top + log(sum(exp(x-top)))
}
.gmde_urban_fullscore_allocation <- function(input,state,contexts,gate) {
    K <- length(contexts);Y <- input$Y
    stopifnot(identical(dim(gate),c(nrow(Y),K)))
    score <- function(k,total,n) .gmde_urban_fullscore_density(total,n,
        state$theta[[k]],contexts[[k]]$F,state$d[k],contexts[[k]]$config$adjustment)
    current <- vapply(seq_len(K),function(k) score(k,state$S[k,],state$N[k]),numeric(1))
    emission <- .gmde_poisson_emission_cpp(Y,.gmde_urban_eta(state$theta,contexts))
    moves <- data.frame(site_id=input$ids,before=state$Z,proposal=state$Z,
        log_ratio=NA_real_,log_target_delta=NA_real_,log_q_forward=NA_real_,
        log_q_reverse=NA_real_,log_u=NA_real_,moved=FALSE)
    for (i in seq_len(nrow(Y))) {
        a <- state$Z[i];other <- setdiff(seq_len(K),a);yi <- Y[i,]
        minus <- state$S[a,]-yi
        removed <- score(a,minus,state$N[a]-1L)
        added <- vapply(other,function(k) score(k,state$S[k,]+yi,state$N[k]+1L),numeric(1))
        H <- emission[i,]+gate[i,]
        H[other] <- H[other]+removed-current[a]+added-current[other]
        stopifnot(all(is.finite(H)))
        forward_normalizer <- .gmde_urban_fullscore_lse(H[other])
        # Normalize against the largest alternative, not against the current
        # class: a dominant current class must not erase the proposal weights.
        q <- exp(H[other]-max(H[other]));q <- q/sum(q)
        b <- other[sample.int(length(other),1L,prob=q)]
        reverse_normalizer <- .gmde_urban_fullscore_lse(H[-b])
        ratio <- forward_normalizer-reverse_normalizer
        logu <- log(runif(1L))
        accept <- logu < min(0,ratio)
        moves$proposal[i] <- b;moves$log_ratio[i] <- ratio
        moves$log_target_delta[i] <- H[b]-H[a]
        moves$log_q_forward[i] <- H[b]-forward_normalizer
        moves$log_q_reverse[i] <- H[a]-reverse_normalizer
        moves$log_u[i] <- logu;moves$moved[i] <- accept
        if (accept) {
            state$Z[i] <- b;state$N[c(a,b)] <- state$N[c(a,b)]+c(-1L,1L)
            state$S[a,] <- minus;state$S[b,] <- state$S[b,]+yi
            current[c(a,b)] <- c(removed,added[match(b,other)])
        }
    }
    # The cached densities were updated sequentially; rebuild guide objects for
    # the unchanged discount/path kernels once the complete label scan finishes.
    state$guides <- lapply(seq_len(K),function(k)
        .gmde_dynamic_guide(state$S[k,],state$N[k],state$d[k],contexts[[k]]))
    list(state=state,moves=moves)
}
.gmde_urban_fullscore_sweep <- function(input,state,contexts,model,graph_step=NULL) {
    stopifnot(model %in% c("graph","mode"))
    cfg <- contexts[[1]]$config;K <- cfg$K
    stopifnot(K==10L,all(vapply(seq_len(K),function(k)
        all(contexts[[k]]$G==diag(k+1L)) &&
        all(contexts[[k]]$config$initial_covariance==diag(c(1,rep(.5,k)))),logical(1))))
    state$guides <- lapply(seq_len(K),function(k)
        .gmde_dynamic_guide(state$S[k,],state$N[k],state$d[k],contexts[[k]]))
    if (model=="graph") {
        field <- .gmde_dynamic_ess(state$field,state$Z,state$spec,cfg$ess_limit)
        state$field <- field$field;gate <- state$field
    } else {
        state$pi <- .gmde_urban_mode_weights(state$N,cfg$dirichlet_alpha)
        gate <- matrix(rep(log(state$pi),each=nrow(input$Y)),nrow(input$Y),K)
    }
    allocation <- .gmde_urban_fullscore_allocation(input,state,contexts,gate)
    state <- allocation$state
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
    list(state=state, moves=allocation$moves,
         field_evaluations=if(model=="graph") field$evaluations else NULL,
         graph_diagnostic=if(model=="graph") graph$diagnostic else NULL,
         graph_accepted=if(model=="graph") graph$accepted else NULL,
         discount_accepted=d_accepted, path_accepted=theta_accepted)
}
