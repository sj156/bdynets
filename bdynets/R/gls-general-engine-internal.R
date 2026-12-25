# Internal all-pairs/covariate GLS engine.
# Mechanically migrated from section6_general_extension/run_general_gls_extension.R.
# Public validation and the reusable all-pairs interface live in general-api.R.

make_all_pairs <- function(graph, cfg = CFG) {
    k <- nrow(graph$edges)
    H <- hop_matrix(graph$A)
    tab <- expand.grid(target = seq_len(k), source = seq_len(k))
    tab <- tab[order(tab$target, tab$source), , drop = FALSE]
    tab$hop <- H[cbind(tab$target, tab$source)]
    raw <- ifelse(tab$target == tab$source, 1, ifelse(is.finite(tab$hop), cfg$affinity_floor + (1 - cfg$affinity_floor) *
        exp(-cfg$affinity_decay * tab$hop), cfg$affinity_floor))
    tab$affinity <- exp(log(raw) - mean(log(raw)))
    tab$pair_id <- seq_len(nrow(tab))
    tab$pair <- paste0(graph$edges$name[tab$source], " -> ", graph$edges$name[tab$target])
    tab$pair_class <- ifelse(tab$target == tab$source, "self", ifelse(tab$hop == 1, "one-hop", ifelse(tab$hop == 2, "two-hop",
        "far/unreachable")))
    rownames(tab) <- NULL
    stopifnot(nrow(tab) == k^2)
    tab
}

# The public dictionary retains physical site IDs for affinity and reporting.
# Numerical kernels index columns of the (possibly rectangular) lag design.
.gls_general_design_pairs <- function(pairs) {
    if (!is.null(pairs$predictor)) pairs$source <- pairs$predictor
    pairs
}

baseline_general <- function(alpha, gamma, Q) {
    out <- outer(rep(1, nrow(Q)), alpha)
    if (ncol(Q))
        out <- out + Q %*% t(gamma)
    out
}

update_general_block <- function(ystar, X, Q, beta, omega, pairs, prior_var, means, cfg = CFG,
    targets = seq_len(ncol(ystar)), current = NULL, pcn_step = 1, ids = NULL, design = NULL) {
    k <- ncol(ystar)
    r <- ncol(beta)
    pQ <- ncol(Q)
    if (is.null(current)) current <- list(alpha = numeric(k), gamma = matrix(0, k, pQ),
        L = matrix(0, nrow(pairs), r), B = numeric(nrow(pairs)))
    if (is.null(ids)) ids <- split(seq_len(nrow(pairs)), pairs$target)
    if (cfg$static_network) {
        # The same conditional Gaussian pCN proposal as Simulation 1, with
        # general-data priors/covariates and the beta time-zero convention mapped.
        shared_cfg <- cfg
        shared_cfg$c_ell <- dynamic_scale(cfg)
        b0 <- attr(beta, "initial")
        if (is.null(b0)) b0 <- rep(0, r)
        proposal <- .gls_study_draw_static_targets(targets, ystar, omega, X, Q,
            rbind(b0, beta), pairs, current$alpha, current$gamma, current$B,
            current$L, prior_var, means, pcn_step, shared_cfg, ids = ids, design = design)
        return(list(alpha = proposal$alpha, gamma = proposal$gamma,
                    B = proposal$theta_bar, L = proposal$L))
    }
    # Retain the supported loading-only/unit-evolution interface as well.
    alpha <- current$alpha; gamma <- current$gamma
    L <- current$L; B <- current$B
    ds <- dynamic_scale(cfg)
    if (is.null(design)) design <- .gls_target_design_cache(X, Q, beta,
        pairs, ids, static = cfg$static_network)
    for (a in targets) {
        ii <- ids[[as.character(a)]]
        src <- pairs$source[ii]
        Z <- .gls_target_design(design, src)
        prec <- c(1/cfg$alpha_prior_sd^2, rep(1/cfg$season_prior_sd^2, pQ), if (cfg$static_network) 1/prior_var[ii], rep(1/(ds^2 * prior_var[ii]), each = r))
        pm <- c(log(means[a]), rep(0, length(prec) - 1L))
        if (!is.null(cfg$baseline_conditional)) {
            baseline <- seq_along(cfg$baseline_conditional$mean)
            prec[baseline] <- cfg$baseline_conditional$precision[a, ]
            pm[baseline] <- cfg$baseline_conditional$mean
        }
        w <- omega[, a]
        rhs <- crossprod(Z, w * ystar[, a]) + prec * pm
        previous <- c(alpha[a], if (pQ) gamma[a, ] else numeric(),
                      as.vector(t(L[ii, , drop = FALSE])))
        draw <- .gls_weighted_pcn(Z, w, prec, rhs, previous, pcn_step)
        alpha[a] <- draw[1L]
        if (pQ)
            gamma[a, ] <- draw[1L + seq_len(pQ)]
        rest <- draw[-seq_len(1L + pQ)]
        if (cfg$static_network) { B[ii] <- rest[seq_along(ii)]; rest <- rest[-seq_along(ii)] }
        L[ii, ] <- matrix(rest, ncol = r, byrow = TRUE)
    }
    list(alpha = alpha, gamma = gamma, B = B, L = L)
}

update_general_targets_with_reference <- function(ystar, X, Q, Y, beta, omega,
    pairs, prior_var, means, current, discount, ref, pcn_step, cfg, ids = NULL,
    H = NULL, offset = NULL) {
    k <- ncol(Y); r <- ncol(beta)
    if (is.null(ids)) ids <- split(seq_len(nrow(pairs)), pairs$target)
    shared <- identical(cfg$seasonal_pooling, "shared") && ncol(Q) > 0L
    target_Q <- if (shared) Q[, FALSE, drop = FALSE] else Q
    if (shared) ystar <- sweep(ystar, 1L, drop(Q %*% current$gamma[1L, ]), "-")
    design <- .gls_target_design_cache(X, target_Q, beta, pairs, ids,
        static = cfg$static_network)
    if (is.null(H)) H <- build_network_array(X, pairs, current$L, r, k)
    if (is.null(offset)) offset <- baseline_general(current$alpha, current$gamma, Q) +
        static_network(X, pairs, current$B, k = k)
    accepted <- proposed <- 0L
    for (targets in .gls_study_make_target_blocks(k, cfg$static_target_block_size)) {
        target_state <- current
        if (shared) target_state$gamma <- current$gamma[, FALSE, drop = FALSE]
        candidate <- update_general_block(ystar, X, target_Q, beta, omega, pairs,
            prior_var, means, cfg, targets, target_state, pcn_step, ids, design)
        if (shared) candidate$gamma <- current$gamma
        # Only the selected target columns change. Keep the accepted reference
        # and all other columns, including after a rejected proposal.
        candidate_H <- H; candidate_offset <- offset
        for (a in targets) {
            ii <- ids[[as.character(a)]]; src <- pairs$source[ii]
            predictors <- .gls_target_predictors(design, src)
            candidate_H[, a, ] <- predictors %*% candidate$L[ii, , drop = FALSE]
            candidate_offset[, a] <- candidate$alpha[a] +
                if (ncol(Q)) as.numeric(Q %*% candidate$gamma[a, ]) else 0
            if (cfg$static_network) candidate_offset[, a] <- candidate_offset[, a] +
                as.numeric(predictors %*% candidate$B[ii])
        }
        correction <- accept_reference(Y, candidate_H, candidate_offset, beta, discount, ref, cfg)
        proposed <- proposed + 1L
        if (correction$accepted) {
            current <- candidate; ref <- correction$ref
            H <- candidate_H; offset <- candidate_offset
            accepted <- accepted + 1L
        }
    }
    c(current, list(reference = ref, accepted = accepted, proposed = proposed,
                    H = H, offset = offset))
}

# Private baseline adapters may supply a training-only start and additional
# chain state. Keep checkpoint handling in the engine for all adapters.
.gls_general_start <- function(Y, X, pairs, L, cfg) NULL

fit_general_chain <- function(Y, X, Q, pairs, means, chain_id, signal, cfg = CFG,
    draw_store = NULL, affinity_features = NULL) {
    pairs <- .gls_general_design_pairs(pairs)
    checkpointing <- !is.null(draw_store$checkpoint_dir)
    previous <- NULL
    if (checkpointing) {
        checkpoint <- file.path(draw_store$checkpoint_dir, sprintf("chain-%04d", chain_id))
        if (!dir.exists(checkpoint)) dir.create(checkpoint, showWarnings = FALSE)
        lock <- .gls_checkpoint_lock(file.path(checkpoint, "chain.lock"))
        on.exit(filelock::unlock(lock), add = TRUE)
        previous <- .gls_restore_chain(checkpoint, draw_store, chain_id)
        if (!is.null(previous$result)) return(previous$result)
    }
    set.seed(method_seed("general MCMC", paste(signal, chain_id), cfg))
    start <- Sys.time()
    TT <- nrow(Y)
    k <- ncol(Y)
    P <- nrow(pairs)
    r <- cfg$factor_dim
    pQ <- ncol(Q)
    reference <- sqrt((TT + 3)/2)
    alpha <- log(colMeans(Y) + 0.1)
    gamma <- matrix(0, k, pQ)
    beta <- matrix(reference, TT, r)
    L <- matrix(0, P, r)
    B <- numeric(P)
    qdim <- r + as.integer(cfg$static_network)
    ids <- split(seq_len(P), pairs$target)
    for (a in seq_len(k)) {
        ii <- ids[[as.character(a)]]
        if (cfg$initialization == "full_glm") {
            Z <- cbind(1, Q, X[, pairs$source[ii], drop = FALSE])
            g <- suppressWarnings(glm.fit(Z, Y[, a], family = poisson()))
            co <- g$coefficients
            co[!is.finite(co)] <- 0
            alpha[a] <- co[1L]
            if (pQ) gamma[a, ] <- co[1L + seq_len(pQ)]
            L[ii, 1L] <- co[-seq_len(1L + pQ)]/reference
            if (cfg$static_network) { B[ii] <- L[ii, 1L] * reference; L[ii, ] <- 0 }
        } else alpha[a] <- log(means[a])
    }
    if (identical(cfg$seasonal_pooling, "shared") && pQ) gamma[,] <- 0
    # Match Simulation 1's nonzero loading and informed state initialization.
    L[,] <- rnorm(length(L), sd = cfg$initial_loading_sd)
    attr(beta, "initial") <- rep(0, r)
    sample_size <- !is.null(cfg$nb_size_prior)
    if (sample_size) {
        # Dispersed starts across chains. The size used in every sweep is
        # updated before the first PG draw, including after a restart.
        multiplier <- c(0.25, 1, 4)[(chain_id - 1L) %% 3L + 1L]
        log_size <- log(cfg$nb_size_prior[["median"]] * multiplier)
        r_nb_t <- NULL
        RNB <- matrix(exp(log_size), TT, k)
    } else {
        r_nb_t <- choose_r_nb_time(Y, cfg)
        RNB <- matrix(r_nb_t, TT, k)
    }
    active0 <- clamp(cfg$expected_active_pairs, 1, P - 1)
    tau_initial <- max((active0/(P - active0))/(sqrt(TT) * reference), cfg$tau_initial_floor)
    tau_prior_scale <- max(cfg$tau_prior_min_scale, cfg$tau_prior_multiplier * tau_initial)
    if (cfg$factor_evolution == "discount") tau_prior_scale <- cfg$discount_tau_scale
    # Keep the prior calculation above independent of this starting value.
    fixed_tau <- cfg$fixed_tau
    estimate_tau <- is.null(fixed_tau)
    interweave_tau <- estimate_tau && cfg$global_scale_interweave
    transport_tau <- estimate_tau && cfg$global_scale_transport
    if ((interweave_tau || transport_tau) && !.gls_valid_scale_variance(tau_prior_scale))
        stop("Global-scale updates require a prior scale with a finite positive square and reciprocal.")
    if (transport_tau) {
        # In wide targets the factorization cost grows with dictionary width.
        # Schedule it from the frozen design and absolute iteration number.
        transport_stride <- max(1L, ceiling(qdim * max(lengths(ids))/TT))
        transport_accepted <- 0L
        transport_log_jump <- 0
    }
    if (interweave_tau) {
        log_RNB <- log(RNB)
        global_scale_accepted <- 0L
        global_scale_log_jump <- 0
    }
    tau_initial <- if (estimate_tau) max(tau_initial, cfg$initial_tau) else fixed_tau
    discount <- if (cfg$factor_evolution == "discount") cfg$discount_grid[
        which.min(abs(cfg$discount_grid - weighted.mean(cfg$discount_grid, cfg$discount_prior)))] else NA_real_
    extension <- NULL
    init <- .gls_general_start(Y, X, pairs, L, cfg)
    if (!is.null(init)) {
        alpha <- init$alpha; gamma <- init$gamma
        B <- init$B; L <- init$L; extension <- init$state
        rm(init)
    }
    H <- build_network_array(X, pairs, L, r, k)
    offset <- baseline_general(alpha, gamma, Q) + static_network(X, pairs, B, k = k)
    initial_ref <- reference_path(Y, H, offset, discount, cfg, keep_mean = TRUE)
    beta[,] <- initial_ref$mean_path
    attr(beta, "initial") <- rep(0, r)
    ref <- initial_ref[c("W", "m", "C")]
    u <- rep(1, P)
    v <- tau_initial^2
    nu <- rinvgamma(P, 1, 1 + 1/u)
    if (estimate_tau) xi <- rinvgamma(1, 1, 1/tau_prior_scale^2 + 1/v)
    learn_affinity <- !is.null(affinity_features)
    affinity_sq <- pairs$affinity^2
    if (learn_affinity) {
        chi <- 1 / cfg$chi_rate
        affinity_sq <- .gls_study_affinity_from_chi(affinity_features, chi)^2
        chi_log_sd <- log(cfg$chi_proposal_sd)
        chi_accepted <- 0L
    }
    n_saved <- floor((cfg$n_iter - cfg$burn_mcmc)/cfg$thin)
    buffer <- .gls_draw_buffer(draw_store, chain_id, n_saved)
    S <- buffer$capacity
    write_draws <- !is.null(buffer$directory)
    alpha_save <- matrix(NA_real_, S, k)
    gamma_save <- array(NA_real_, c(S, k, pQ))
    beta_save <- array(NA_real_, c(S, TT, r))
    final_beta <- matrix(NA_real_, S, r)
    L_save <- array(NA_real_, c(S, P, r))
    amplitude <- theta_average <- matrix(NA_real_, S, P)
    tau_save <- network_rms <- numeric(S)
    B_save <- matrix(NA_real_, S, P)
    discount_save <- reference_mean <- reference_variance <- initial_beta <- numeric(S)
    if (learn_affinity) chi_save <- numeric(S)
    if (sample_size) size_save <- numeric(S)
    adaptive_baseline <- identical(cfg$baseline_pooling, "adaptive")
    if (adaptive_baseline) {
        pooling <- .gls_pooling_initial(Y)
        shared_calendar <- pQ > 0L && identical(cfg$seasonal_pooling, "shared")
        hierarchical <- pQ > 0L && (is.null(cfg$seasonal_pooling) || identical(cfg$seasonal_pooling, "hierarchical"))
        labels <- "(Intercept)"
        if (hierarchical) labels <- c(labels, if (is.null(colnames(Q))) paste0("x",seq_len(pQ)) else colnames(Q))
        baseline_global_scale <- baseline_center <- matrix(NA_real_, S, length(labels),
            dimnames = list(NULL, labels))
    }
    draw_arrays <- function() {
        draws <- list(B = B_save, discount = discount_save, initial_beta = initial_beta,
            reference_mean = reference_mean, reference_variance = reference_variance,
            alpha = alpha_save, gamma = gamma_save, beta_path = beta_save,
            final_beta = final_beta, L = L_save, amplitude = amplitude,
            theta_average = theta_average, tau = tau_save, network_rms = network_rms)
        if (learn_affinity) draws$chi <- chi_save
        if (sample_size) draws$nb_size <- size_save
        if (adaptive_baseline) {
            draws$baseline_center <- baseline_center
            draws$baseline_global_scale <- baseline_global_scale
        }
        draws
    }
    covariance_accepted <- covariance_proposed <- 0L
    static_log_step <- log(cfg$static_pcn_initial_step)
    coefficient_trace <- data.frame(iteration = seq_len(cfg$n_iter), accepted = 0L,
        proposed = 0L, acceptance = 0, pcn_step = NA_real_, next_pcn_step = NA_real_,
        warmup = seq_len(cfg$n_iter) <= cfg$burn_mcmc)
    si <- 0L
    last_saved_iteration <- 0L
    if (estimate_tau) move_sd <- log(cfg$scale_move_initial_sd)
    accepted <- proposed <- 0L
    scale_log_jump <- 0
    interweave_steps <- cfg$interweave_steps
    interweave_log_sd <- log(cfg$interweave_initial_sd)
    interweave_accepted <- 0L
    shift_accepted <- 0L
    interweave_log_jump <- 0
    last_iteration <- 0L
    elapsed_before <- 0
    hybrid <- isTRUE(cfg$hybrid_sampler)
    hybrid_accepted <- c(tau = 0L, chi = 0L)
    local_refresh_edges <- local_refresh_blocks <- 0L
    if (checkpointing) {
        state_names <- .gls_general_state_names(estimate_tau, learn_affinity)
        if (sample_size) state_names <- c(state_names, "log_size")
        if (!is.null(extension)) state_names <- c(state_names, "extension")
        if (cfg$factor_shift) state_names <- c(state_names, "shift_accepted")
        if (adaptive_baseline) state_names <- c(state_names, "pooling")
        if (hybrid) state_names <- c(state_names, "hybrid_accepted")
        if (hybrid || cfg$local_prior_refresh) state_names <- c(state_names, "local_refresh_edges", "local_refresh_blocks")
        if (interweave_tau) state_names <- c(state_names, "global_scale_accepted", "global_scale_log_jump")
        if (transport_tau) state_names <- c(state_names, "transport_accepted", "transport_log_jump")
    }
    if (!is.null(previous)) {
        last_iteration <- previous$iteration
        elapsed_before <- previous$elapsed
        list2env(previous$state, envir = environment())
        coefficient_trace[seq_len(last_iteration), ] <- previous$trace
        buffer[names(previous$index)] <- previous$index
        last_saved_iteration <- buffer$last_iteration
        assign(".Random.seed", previous$rng, envir = .GlobalEnv)
        rm(previous)
    }
    collapse_discount <- identical(cfg$discount_update, "collapsed")
    for (iter in seq.int(last_iteration + 1L, cfg$n_iter)) {
        iter_accepted <- iter_proposed <- 0L
        pcn_step <- exp(static_log_step)
        # H, offset and ref follow the last accepted coefficient state.
        if (!collapse_discount) {
            discount_update <- update_discount(Y, H, offset, beta, cfg,
                current_discount = discount, current_ref = ref)
            discount <- discount_update$discount; ref <- discount_update$ref
        }
        eta <- offset + network_contribution(H, beta)
        if (sample_size) {
            log_size <- .gls_log_size_step(log_size, as.numeric(Y), exp(as.numeric(eta)),
                                           cfg$nb_size_prior)
            RNB[] <- exp(log_size)
            if (interweave_tau) log_RNB <- log(RNB)
        }
        zeta <- as.numeric(eta) - log(as.numeric(RNB))
        omega <- matrix(BayesLogit::rpg(length(zeta), h = as.numeric(Y) + as.numeric(RNB), z = zeta), TT, k)
        omega <- pmax(omega, 1e-10)
        ystar <- log(RNB) + (Y - RNB)/(2 * omega)
        if (adaptive_baseline) {
            pooling <- .gls_pooling_update(pooling, alpha)
            if (hierarchical) pooling <- .gls_calendar_update(pooling, gamma, cfg$season_prior_sd)
            cfg$baseline_conditional <- .gls_baseline_conditional(pooling)
        }
        prior_var <- v * u * affinity_sq
        if (any(!is.finite(prior_var) | prior_var <= 0)) stop("Non-finite shrinkage variance.")
        for (ss in seq_len(cfg$state_block_substeps)) {
            if (collapse_discount) {
                # After refreshing omega, draw discount and path jointly before
                # any coefficient update that conditions on the sampled path.
                joint <- .gls_draw_discount_factor(Y, H, offset, ystar - offset,
                    omega, cfg, discount, ref, sample_discount = ss == 1L)
                discount <- joint$discount; ref <- joint$ref; beta <- joint$beta
            } else {
                beta <- ffbs_factor_identified(ystar - offset, H, omega, W = ref$W, backend = cfg$backend)
            }
            if (adaptive_baseline && shared_calendar) {
                proposal <- .gls_shared_calendar_draw(ystar, omega, Q, offset,
                    network_contribution(H, beta), alpha, gamma, pooling, pcn_step, cfg$season_prior_sd)
                common <- accept_reference(Y, H, proposal$offset, beta, discount, ref, cfg)
                if (common$accepted) {
                    alpha <- proposal$alpha; gamma <- proposal$gamma; offset <- proposal$offset
                    pooling$mean <- proposal$mean; cfg$baseline_conditional$mean <- pooling$mean
                    ref <- common$ref
                }
                iter_accepted <- iter_accepted + as.integer(common$accepted)
                iter_proposed <- iter_proposed + 1L
            }
            block <- update_general_targets_with_reference(ystar, X, Q, Y, beta, omega,
                pairs, prior_var, means, list(alpha = alpha, gamma = gamma, B = B, L = L),
                discount, ref, pcn_step, cfg, ids, H = H, offset = offset)
            alpha <- block$alpha; gamma <- block$gamma; L <- block$L; B <- block$B
            ref <- block$reference; H <- block$H; offset <- block$offset
            iter_accepted <- iter_accepted + block$accepted
            iter_proposed <- iter_proposed + block$proposed
        }
        covariance_accepted <- covariance_accepted + iter_accepted
        covariance_proposed <- covariance_proposed + iter_proposed
        iter_interweave_accepted <- 0L
        if (interweave_steps > 0L) {
            for (step in seq_len(interweave_steps)) {
                iw <- interweave_general_loading_factor(Y, H, offset, beta, L,
                    prior_var, discount, ref, exp(interweave_log_sd), cfg)
                beta <- iw$beta; L <- iw$L; ref <- iw$reference; H <- iw$H
                iter_interweave_accepted <- iter_interweave_accepted + iw$accepted
                interweave_log_jump <- interweave_log_jump + iw$jump
            }
            interweave_accepted <- interweave_accepted + iter_interweave_accepted
        }
        if (cfg$factor_shift) {
            shift <- .gls_shift_factor(Y, H, offset, B, L, beta, prior_var, discount, ref, cfg)
            if (!is.null(shift)) {
                B <- shift$B; beta <- shift$beta; offset <- shift$offset; ref <- shift$ref
                shift_accepted <- shift_accepted + 1L
            }
        }
        if (transport_tau && (iter - 1L) %% transport_stride == 0L) {
            # PG weights still condition this block; the local prior refresh
            # later in this iteration integrates them out.
            move_tau <- .gls_transport_global_scale(Y, X, pairs, ids,
                baseline_general(alpha, gamma, Q), ystar, omega, B, L, H, offset, beta,
                discount, ref, v, u, affinity_sq, tau_prior_scale, cfg)
            transport_accepted <- transport_accepted + move_tau$accepted
            transport_log_jump <- transport_log_jump + abs(log(move_tau$v) - log(v))/2
            v <- move_tau$v; B <- move_tau$B; L <- move_tau$L
            H <- move_tau$H; offset <- move_tau$offset; ref <- move_tau$ref
            xi <- rinvgamma(1, 1, 1/tau_prior_scale^2 + 1/v)
        }
        L2 <- B^2 + rowSums(L^2)/dynamic_scale(cfg)^2
        for (ss in seq_len(cfg$shrinkage_substeps)) {
            u <- rinvgamma(P, (qdim + 1)/2, 1/nu + L2/(2 * v * affinity_sq))
            nu <- rinvgamma(P, 1, 1 + 1/u)
            if (estimate_tau) {
                v <- rinvgamma(1, (qdim * P + 1)/2, 1/xi + 0.5 * sum(L2/(u * affinity_sq)))
                xi <- rinvgamma(1, 1, 1/tau_prior_scale^2 + 1/v)
            }
        }
        if (estimate_tau) {
            move <- joint_horseshoe_scale_move(v, u, tau_prior_scale, exp(move_sd), cfg$scale_move_steps)
            scale_log_jump <- scale_log_jump + abs(log(move$v) - log(v))/2
            v <- move$v
            u <- move$u
            accepted <- accepted + move$accepted
            proposed <- proposed + cfg$scale_move_steps
            if (hybrid || !cfg$local_prior_refresh) nu <- rinvgamma(P, 1, 1 + 1/u)
            if (!interweave_tau) xi <- rinvgamma(1, 1, 1/tau_prior_scale^2 + 1/v)
        }
        if (!hybrid && cfg$local_prior_refresh) {
            local <- .gls_refresh_local(Y, RNB, X, pairs, ids, B, L, H, offset,
                beta, discount, ref, v, u, affinity_sq, cfg)
            B <- local$B; L <- local$L; H <- local$H; offset <- local$offset
            ref <- local$ref; u <- local$u
            local_refresh_edges <- local_refresh_edges + local$accepted_edges
            local_refresh_blocks <- local_refresh_blocks + local$accepted_block
            L2 <- B^2 + rowSums(L^2)/dynamic_scale(cfg)^2
            # Local-scale auxiliaries were integrated out for the independence move.
            nu <- rinvgamma(P, 1, 1 + 1/u)
        }
        if (interweave_tau) {
            global <- .gls_noncentered_global_scale(Y, RNB, log_RNB,
                baseline_general(alpha, gamma, Q), offset, H, beta, discount, ref,
                v, tau_prior_scale, cfg)
            v <- global$v
            B <- B * global$ratio
            L <- L * global$ratio
            L2 <- B^2 + rowSums(L^2)/dynamic_scale(cfg)^2
            H <- global$H; offset <- global$offset; ref <- global$ref
            global_scale_accepted <- global_scale_accepted + global$accepted
            global_scale_log_jump <- global_scale_log_jump + abs(log(global$ratio))
            xi <- rinvgamma(1, 1, 1/tau_prior_scale^2 + 1/v)
        }
        if (learn_affinity) {
            chi_move <- .gls_study_update_chi(chi, affinity_features, L2, u, v,
                exp(chi_log_sd), cfg, qdim = qdim)
            if (chi_move$accepted) {
                chi <- chi_move$chi
                affinity_sq <- .gls_study_affinity_from_chi(affinity_features, chi)^2
            }
            chi_accepted <- chi_accepted + chi_move$accepted
        }
        if (hybrid) {
            step <- .gls_hybrid(Y, RNB, X, pairs, ids, B, L, H, offset, beta,
                discount, ref, v, u, affinity_sq, tau_prior_scale, cfg,
                affinity_features, if (learn_affinity) chi else NULL)
            if (cfg$local_scale_transport)
                step <- .gls_local_transport(step, Y, RNB, X, pairs, ids, beta, discount,
                    tau_prior_scale, cfg, affinity_features)
            B <- step$B; L <- step$L; H <- step$H; offset <- step$offset
            ref <- step$ref; v <- step$v; u <- step$u; affinity_sq <- step$affinity_sq
            if (learn_affinity) chi <- step$chi
            hybrid_accepted <- hybrid_accepted + step$accepted
            local_refresh_edges <- local_refresh_edges + step$accepted_edges
            local_refresh_blocks <- local_refresh_blocks + step$accepted_block
            nu <- rinvgamma(P, 1, 1 + 1/u)
            if (estimate_tau) xi <- rinvgamma(1, 1, 1/tau_prior_scale^2 + 1/v)
        }
        if (iter <= cfg$burn_mcmc) {
            if (learn_affinity) {
                gain <- cfg$chi_adapt_rate/sqrt(iter)
                chi_log_sd <- clamp(chi_log_sd + gain *
                    (chi_move$accepted - cfg$chi_target_acceptance), log(0.002), log(0.5))
            }
            static_gain <- cfg$static_pcn_adapt_rate/sqrt(iter)
            static_log_step <- clamp(static_log_step + static_gain *
                (iter_accepted/max(iter_proposed, 1L) - cfg$static_pcn_target_acceptance),
                log(cfg$static_pcn_min_step), log(cfg$static_pcn_max_step))
            if (estimate_tau) {
                gain <- cfg$scale_move_adapt_rate/sqrt(iter)
                move_sd <- clamp(move_sd + gain * (move$accepted/cfg$scale_move_steps -
                    cfg$scale_move_target_acceptance), log(cfg$scale_move_min_sd), log(cfg$scale_move_max_sd))
            }
            if (interweave_steps > 0L) {
                gain <- cfg$interweave_adapt_rate/sqrt(iter)
                interweave_log_sd <- clamp(interweave_log_sd + gain *
                    (iter_interweave_accepted/interweave_steps - cfg$interweave_target_acceptance),
                    log(cfg$interweave_min_sd), log(cfg$interweave_max_sd))
            }
        }
        coefficient_trace[iter, c("accepted", "proposed", "acceptance", "pcn_step", "next_pcn_step")] <-
            list(iter_accepted, iter_proposed, iter_accepted/max(iter_proposed, 1L),
                 pcn_step, exp(static_log_step))
        if (iter == min(cfg$startup_check_iteration, cfg$n_iter)) {
            if (covariance_accepted < cfg$startup_min_static_accepts ||
                covariance_accepted/max(covariance_proposed, 1L) < cfg$startup_min_static_acceptance)
                stop(sprintf("Startup protection: coefficient blocks did not move (chain=%d, accepted=%d/%d).",
                    chain_id, covariance_accepted, covariance_proposed))
            if (any(!is.finite(beta)) || max(abs(beta)) > cfg$startup_beta_abs_limit)
                stop("Startup protection: factor path is unstable (chain=", chain_id, ").")
        }
        if (iter > cfg$burn_mcmc && (iter - cfg$burn_mcmc)%%cfg$thin == 0L) {
            si <- si + 1L
            alpha_save[si, ] <- alpha
            if (pQ)
                gamma_save[si, , ] <- gamma
            beta_save[si, , ] <- beta
            final_beta[si, ] <- beta[TT, ]
            L_save[si, , ] <- L
            B_save[si, ] <- B
            discount_save[si] <- discount
            reference_mean[si] <- ref$m; reference_variance[si] <- ref$C
            initial_beta[si] <- attr(beta, "initial")
            mean_dynamic <- as.numeric(L %*% colMeans(beta))
            second_dynamic <- rowSums((L %*% (crossprod(beta)/TT)) * L)
            amplitude[si, ] <- sqrt(pmax(0, B^2 + 2*B*mean_dynamic + second_dynamic))
            theta_average[si, ] <- B + mean_dynamic
            tau_save[si] <- if (estimate_tau) sqrt(v) else fixed_tau
            if (learn_affinity) chi_save[si] <- chi
            if (sample_size) size_save[si] <- exp(log_size)
            if (adaptive_baseline) {
                baseline_center[si, ] <- c(pooling$mean, pooling$calendar_mean)
                baseline_global_scale[si, ] <- c(exp(pooling$log_global), sqrt(as.numeric(pooling$calendar_variance)))
            }
            network_rms[si] <- sqrt(mean((offset - baseline_general(alpha, gamma, Q) +
                network_contribution(H, beta))^2))
            if (write_draws) {
                last_saved_iteration <- iter
                if (si == S) {
                    buffer <- .gls_write_draw_chunk(buffer, draw_arrays(), si, iter)
                    si <- 0L
                }
            }
        }
        if (checkpointing && iter < cfg$n_iter && iter %% draw_store$checkpoint_every == 0L) {
            if (si > 0L) {
                buffer <- .gls_write_draw_chunk(buffer, draw_arrays(), si, last_saved_iteration)
                si <- 0L
            }
            record <- list(iteration = iter, chain_id = chain_id, index = .gls_draw_chunks(buffer),
                rng = get(".Random.seed", envir = .GlobalEnv),
                state = mget(state_names, envir = environment(), inherits = FALSE),
                trace = coefficient_trace[seq_len(iter), , drop = FALSE],
                elapsed = elapsed_before + as.numeric(difftime(Sys.time(), start, units = "secs")))
            .gls_commit_chain(record, checkpoint)
            rm(record)
        }
        if (cfg$progress_every > 0L &&
            (iter == 1L || iter %% cfg$progress_every == 0L || iter == cfg$n_iter)) {
            progress_with_eta(sprintf("general GLS; q=%.2f; chain %d", signal, chain_id), iter, cfg$n_iter, start)
            message(sprintf("  coefficient blocks accepted: %d/%d; pCN step: %.4g",
                covariance_accepted, covariance_proposed, pcn_step))
        }
    }
    if (write_draws && si > 0L)
        buffer <- .gls_write_draw_chunk(buffer, draw_arrays(), si, last_saved_iteration)
    coefficient_trace$chain <- chain_id
    metadata <- list(covariance_acceptance = covariance_accepted/max(covariance_proposed, 1L),
        coefficient_trace = coefficient_trace, static_pcn_final_step = exp(static_log_step),
        covariance_accepted = covariance_accepted, covariance_proposed = covariance_proposed,
        chain_id = chain_id, worker_pid = Sys.getpid(), r_nb_t = r_nb_t,
        tau_initial = tau_initial, tau_prior_scale = if (estimate_tau) tau_prior_scale else NA_real_,
        scale_move_acceptance = if (estimate_tau) accepted/proposed else NA_real_,
        scale_move_mean_abs_log_jump = if (estimate_tau) scale_log_jump/cfg$n_iter else NA_real_,
        interweave_acceptance = if (interweave_steps > 0L)
            interweave_accepted/(as.double(interweave_steps) * cfg$n_iter) else NA_real_,
        interweave_mean_abs_log_jump = if (interweave_steps > 0L)
            interweave_log_jump/(as.double(interweave_steps) * cfg$n_iter) else NA_real_,
        elapsed = elapsed_before + as.numeric(difftime(Sys.time(), start, units = "secs")))
    if (cfg$factor_shift) metadata$factor_shift_acceptance <- shift_accepted / cfg$n_iter
    if (hybrid) {
        if (estimate_tau) metadata$hybrid_tau_acceptance <- hybrid_accepted[["tau"]] / cfg$n_iter
        if (learn_affinity) metadata$hybrid_chi_acceptance <- hybrid_accepted[["chi"]] / cfg$n_iter
    }
    if (hybrid || cfg$local_prior_refresh) {
        metadata$local_refresh_edges <- local_refresh_edges
        metadata$local_refresh_blocks <- local_refresh_blocks
    }
    if (interweave_tau) {
        metadata$global_scale_acceptance <- global_scale_accepted/cfg$n_iter
        metadata$global_scale_mean_abs_log_jump <- global_scale_log_jump/cfg$n_iter
    }
    if (transport_tau) {
        steps <- ceiling(cfg$n_iter/transport_stride)
        metadata$global_transport_steps <- steps
        metadata$global_transport_acceptance <- transport_accepted/steps
        metadata$global_transport_mean_abs_log_jump <- transport_log_jump/steps
    }
    if (learn_affinity) {
        metadata$chi_acceptance <- chi_accepted/cfg$n_iter
        metadata$chi_final_step <- exp(chi_log_sd)
    }
    if (write_draws) {
        index <- .gls_draw_chunks(buffer)
        result <- c(metadata, list(draw_chunks = index))
        if (checkpointing) .gls_commit_chain(list(iteration = cfg$n_iter, chain_id = chain_id,
            index = index, result = result), checkpoint)
        return(result)
    }
    .gls_merge_chain_draws(draw_arrays(), metadata)
}

fit_general_chains_psock <- function(ids, workers, Y, X, Q, pairs, means, signal, cfg,
    draw_store, affinity_features) {
    cluster <- parallel::makePSOCKcluster(workers, rscript_args = "--vanilla", outfile = "")
    on.exit(try(parallel::stopCluster(cluster), silent = TRUE), add = TRUE)

    # Set library paths before workers deserialize the package function.
    package_path <- normalizePath(getNamespaceInfo(asNamespace("bdynets"), "path"), winslash = "/")
    initialize <- function(paths, package_path) {
        .libPaths(paths)
        installed <- loadNamespace("bdynets")
        worker_path <- normalizePath(getNamespaceInfo(installed, "path"), winslash = "/")
        if (!identical(worker_path, package_path)) stop("Worker loaded a different bdynets installation.")
        NULL
    }
    environment(initialize) <- baseenv()
    parallel::clusterCall(cluster, initialize, unique(c(dirname(package_path), .libPaths())), package_path)
    # Use argument names distinct from both parLapply() and clusterApply().
    worker <- function(chain_id, observations, lags, covariates, pairs, means, signal, cfg,
        draw_store, affinity_features) {
        fit_general_chain(observations, lags, covariates, pairs, means, chain_id, signal, cfg,
            draw_store = draw_store, affinity_features = affinity_features)
    }
    environment(worker) <- environment(fit_general_chain)
    parallel::parLapply(cluster, ids, worker,
        observations = Y, lags = X, covariates = Q, pairs = pairs, means = means,
        signal = signal, cfg = cfg, draw_store = draw_store, affinity_features = affinity_features)
}

fit_general_gls <- function(Y, X, Q, pairs, means, signal, cfg = CFG, draw_store = NULL,
    affinity_features = NULL, max_workers = NULL) {
    start <- Sys.time()
    ids <- seq_len(cfg$n_chains)
    worker <- function(ch) fit_general_chain(Y, X, Q, pairs, means, ch, signal, cfg,
        draw_store = draw_store, affinity_features = affinity_features)
    cores <- parallel::detectCores(logical = FALSE)
    if (is.na(cores) || cores < 1L) cores <- 1L
    if (!is.null(max_workers)) cores <- min(cores, as.integer(max_workers))
    workers <- if (isTRUE(cfg$parallel_chains)) min(length(ids), cores) else 1L
    chains <- if (workers == 1L) {
        lapply(ids, worker)
    } else if (.Platform$OS.type == "windows") {
        fit_general_chains_psock(ids, workers, Y, X, Q, pairs, means, signal, cfg,
            draw_store, affinity_features)
    } else {
        parallel::mclapply(ids, worker, mc.cores = workers)
    }
    .gls_check_chains(chains, ids)
    if (!is.null(draw_store)) {
        return(list(label = "GLS, all ordered pairs", pairs = pairs, chains = chains,
            draw_store = draw_store, elapsed = as.numeric(difftime(Sys.time(), start, units = "secs"))))
    }
    .gls_combine_general_chains(chains, pairs, cfg,
        as.numeric(difftime(Sys.time(), start, units = "secs")))
}

.gls_combine_general_chains <- function(chains, pairs, cfg, elapsed) {
    fit <- list(label = "GLS, all ordered pairs", B = do.call(rbind, lapply(chains, `[[`, "B")), discount = unlist(lapply(chains, `[[`, "discount")), initial_beta = unlist(lapply(chains, `[[`, "initial_beta")), reference_mean = unlist(lapply(chains, `[[`, "reference_mean")), reference_variance = unlist(lapply(chains, `[[`, "reference_variance")), covariance_acceptance = vapply(chains, `[[`, numeric(1), "covariance_acceptance"),
        coefficient_trace = do.call(rbind, lapply(chains, `[[`, "coefficient_trace")),
        static_pcn_final_step = vapply(chains, `[[`, numeric(1), "static_pcn_final_step"),
        covariance_accepted = vapply(chains, `[[`, integer(1), "covariance_accepted"),
        covariance_proposed = vapply(chains, `[[`, integer(1), "covariance_proposed"),
        factor_evolution = cfg$factor_evolution, static_network = cfg$static_network, discount_occupancy = discount_occupancy(chains, cfg), pairs = pairs, chains = chains, chain_id = unlist(lapply(chains, function(z) rep(z$chain_id,
        nrow(z$alpha)))), alpha = do.call(rbind, lapply(chains, `[[`, "alpha")), gamma = bind_array3(lapply(chains, `[[`,
        "gamma")), final_beta = do.call(rbind, lapply(chains, `[[`, "final_beta")), beta_path = bind_array3(lapply(chains,
        `[[`, "beta_path")), L = bind_array3(lapply(chains, `[[`, "L")), amplitude = do.call(rbind, lapply(chains, `[[`,
        "amplitude")), theta_average = do.call(rbind, lapply(chains, `[[`, "theta_average")), tau = unlist(lapply(chains,
        `[[`, "tau")), network_rms = unlist(lapply(chains, `[[`, "network_rms")), r_nb_t = chains[[1L]]$r_nb_t, elapsed = elapsed)
    if (identical(cfg$baseline_pooling, "adaptive")) {
        for (field in c("baseline_center", "baseline_global_scale"))
            fit[[field]] <- do.call(rbind, lapply(chains, `[[`, field))
    }
    if (!is.null(chains[[1L]]$chi)) fit$chi <- unlist(lapply(chains, `[[`, "chi"))
    if (!is.null(cfg$nb_size_prior)) fit$nb_size <- unlist(lapply(chains, `[[`, "nb_size"))
    fit
}

.gls_general_prediction_fields <- c("alpha", "gamma", "final_beta", "B", "L",
                                    "discount", "reference_mean", "reference_variance")

.gls_general_draw_view <- function(fit, ids, fields) {
    if ("final_beta" %in% fields && !is.null(fit$control$nb_size_prior))
        fields <- union(fields, "nb_size")
    view <- .gls_general_draw_fields(fit, ids, fields)
    view$pairs <- fit$pairs
    view$factor_evolution <- fit$control$factor_evolution
    view
}

predict_general_gls <- function(fit, X, Q, Y, rows, conditioning_rows = integer(0), d = NULL, label = fit$label, signal,
    cfg = CFG) {
    ids <- .gls_general_draw_indices(.gls_general_chain_ids(fit), cfg$predictive_draws,
        method_seed("general prediction", paste(label, signal), cfg))
    if (!is.null(fit$draw_store)) {
        fit <- .gls_general_draw_view(fit, ids, .gls_general_prediction_fields)
        ids <- seq_along(ids)
    }
    Hn <- length(rows)
    k <- ncol(Y)
    r <- ncol(fit$final_beta)
    lam <- array(NA_real_, c(Hn, k, length(ids)))
    sequential <- c(conditioning_rows, rows)
    Xseq <- X[sequential, , drop = FALSE]; Qseq <- Q[sequential, , drop = FALSE]
    sizes <- fit$nb_size[ids]
    if (is.null(sizes)) rn <- vapply(sequential, function(tt)
        r_nb_from_previous(Y[max(1L, tt - 1L), ], cfg), numeric(1L))
    set.seed(method_seed("general factor forecast", paste(label, signal), cfg))
    for (jj in seq_along(ids)) {
        s <- ids[jj]
        alpha <- fit$alpha[s, ]
        gamma <- fit$gamma[s, , , drop = TRUE]
        if (ncol(Q) == 1L)
            gamma <- matrix(gamma, ncol = 1L)
        beta <- fit$final_beta[s, ]
        ref <- stored_reference(fit, s)
        discount <- stored_discount(fit, s)
        evolution <- stored_evolution(fit)
        L <- fit$L[s, , , drop = TRUE]
        if (r == 1L)
            L <- matrix(L, ncol = 1L)
        design <- .gls_general_prediction_design(Xseq, Qseq, fit$pairs, alpha,
            gamma, if (is.null(fit$B)) NULL else fit$B[s, ], L, d)
        for (pos in seq_along(sequential)) {
            tt <- sequential[pos]
            Ht <- matrix(design$H[pos, , ], k, r)
            base <- design$base[pos, ]
            step <- forecast_factor_step(beta, ref, discount, evolution, Ht, base,
                Y[tt, ], if (is.null(sizes)) rn[pos] else sizes[jj],
                reference_backend = cfg$reference_backend)
            eta <- step$eta
            beta <- step$beta; ref <- step$ref
            h <- pos - length(conditioning_rows)
            if (h > 0L)
                lam[h, , jj] <- exp(clamp(eta, -15, 12))
        }
    }
    set.seed(method_seed("general predictive counts", paste(label, signal), cfg))
    if (!is.null(sizes)) {
        counts <- array(0L, dim(lam))
        for (jj in seq_along(sizes))
            counts[, , jj] <- stats::rnbinom(Hn * k, size = sizes[jj], mu = lam[, , jj])
        return(list(label = label, lambda = lam, y = counts, nb_size = sizes))
    }
    list(label = label, lambda = lam, y = array(rpois(length(lam), lam), dim(lam)))
}

validation_general_loss <- function(fit, X, Q, Y, rows, d, draw_ids, seed, cfg = CFG, criterion = "mean_neg_log_prob") {
    k <- ncol(Y)
    r <- ncol(fit$final_beta)
    lambda <- array(NA_real_, c(length(rows), k, length(draw_ids)))
    Xseq <- X[rows, , drop = FALSE]; Qseq <- Q[rows, , drop = FALSE]
    sizes <- fit$nb_size[draw_ids]
    if (is.null(sizes)) rn <- vapply(rows, function(tt)
        r_nb_from_previous(Y[max(1L, tt - 1L), ], cfg), numeric(1L))
    set.seed(seed)
    for (i in seq_along(draw_ids)) {
        s <- draw_ids[i]
        alpha <- fit$alpha[s, ]
        gamma <- fit$gamma[s, , , drop = TRUE]
        if (ncol(Q) == 1L)
            gamma <- matrix(gamma, ncol = 1L)
        beta <- fit$final_beta[s, ]
        ref <- stored_reference(fit, s)
        discount <- stored_discount(fit, s)
        evolution <- stored_evolution(fit)
        L <- fit$L[s, , , drop = TRUE]
        if (r == 1L)
            L <- matrix(L, ncol = 1L)
        design <- .gls_general_prediction_design(Xseq, Qseq, fit$pairs, alpha,
            gamma, if (is.null(fit$B)) NULL else fit$B[s, ], L, d)
        for (h in seq_along(rows)) {
            tt <- rows[h]
            Ht <- matrix(design$H[h, , ], k, r)
            base <- design$base[h, ]
            step <- forecast_factor_step(beta, ref, discount, evolution, Ht, base,
                Y[tt, ], if (is.null(sizes)) rn[h] else sizes[i],
                reference_backend = cfg$reference_backend)
            eta <- step$eta
            beta <- step$beta; ref <- step$ref
            lambda[h, , i] <- exp(clamp(eta, -15, 12))
        }
    }
    gls_dss_validation_loss(Y[rows, , drop = FALSE], lambda, criterion, nb_size = sizes)
}

.gls_general_prediction_design <- function(X, Q, pairs, alpha, gamma, B, L, d = NULL) {
    loadings <- if (is.null(d)) L else L * d
    pairs <- .gls_general_design_pairs(pairs)
    list(H = build_network_array(X, pairs, loadings, ncol(L), length(alpha)),
        base = baseline_general(alpha, gamma, Q) + static_network(X, pairs, B, d, length(alpha)))
}

run_general_dss <- function(fit, Xtrain, Qtrain, Xall, Qall, Y, validation, signal, cfg = CFG,
    path_only = FALSE, keep_own = FALSE, criterion = "mean_neg_log_prob") {
    chain_ids <- .gls_general_chain_ids(fit)
    draws <- .gls_general_draw_indices(chain_ids, cfg$dss_max_draws, method_seed("general DSS", signal, cfg))
    disk_fit <- NULL
    if (!is.null(fit$draw_store)) {
        disk_fit <- fit
        fit <- .gls_general_draw_view(disk_fit, draws, c("alpha", "gamma", "B", "L", "beta_path", "final_beta"))
        draws <- seq_along(draws)
    }
    k <- ncol(Y)
    sources <- .gls_general_design_pairs(fit$pairs)$source
    P <- nrow(fit$pairs)
    fixed <- keep_own & fit$pairs$source == fit$pairs$target
    objective <- vector("list", k)
    for (a in seq_len(k)) {
        ii <- which(fit$pairs$target == a)
        src <- sources[ii]
        m <- length(ii)
        G <- matrix(0, m, m)
        cv <- numeric(m)
        yy <- 0
        for (s in draws) {
            beta <- matrix(fit$beta_path[s, , , drop = TRUE], nrow(Xtrain), ncol(fit$final_beta))
            Ls <- matrix(fit$L[s, ii, , drop = TRUE], m, ncol(fit$final_beta))
            U <- sweep(beta %*% t(Ls), 2L, if (is.null(fit$B)) rep(0, m) else fit$B[s, ii], "+") * Xtrain[, src, drop = FALSE]
            ynet <- rowSums(U)
            gamma <- fit$gamma[s, a, , drop = TRUE]
            base <- fit$alpha[s, a] + if (ncol(Qtrain))
                as.numeric(Qtrain %*% gamma)
            else 0
            w <- if (cfg$dss_weight == "intensity")
                exp(clamp(base + ynet, -10, 10))
            else rep(1, nrow(Xtrain))
            Uw <- U * sqrt(w)
            yw <- ynet * sqrt(w)
            G <- G + crossprod(Uw)
            cv <- cv + as.numeric(crossprod(Uw, yw))
            yy <- yy + sum(yw^2)
        }
        if (any(fixed[ii])) {
            # The own-history contribution appears on both sides of the
            # projection with multiplier one. The residual target is the sum
            # of the cross-site columns. Weights still use the full intensity.
            free <- !fixed[ii]
            ii <- ii[free]
            G <- G[free, free, drop = FALSE]
            cv <- rowSums(G)
            yy <- sum(G)
        }
        n <- length(draws) * nrow(Xtrain)
        objective[[a]] <- list(ii = ii, G = G/n, cv = cv/n, yy = yy/n)
    }
    lmax <- max(2 * unlist(lapply(objective, `[[`, "cv"), use.names = FALSE), 1e-10)
    lambdas <- exp(seq(log(lmax), log(lmax * cfg$dss_lambda_min_ratio), length.out = cfg$dss_n_lambda))
    D <- matrix(0, P, length(lambdas))
    for (a in seq_len(k)) {
        z <- objective[[a]]
        if (length(z$ii)) D[z$ii, ] <- nnlasso_path(z$G, z$cv, lambdas)
    }
    D <- cbind(numeric(P), D, rep(1, P))
    D[fixed, ] <- 1
    lambdas <- c(Inf, lambdas, 0)
    type <- c("zero network", rep("DSS path", cfg$dss_n_lambda), "continuous full")
    support <- D > cfg$dss_zero_tolerance
    sig <- apply(support, 2L, paste0, collapse = "")
    keep <- !duplicated(sig, fromLast = TRUE)
    D <- D[, keep, drop = FALSE]
    lambdas <- lambdas[keep]
    type <- type[keep]
    support <- support[, keep, drop = FALSE]
    sizes <- colSums(support)
    ord <- order(sizes, -lambdas)
    D <- D[, ord, drop = FALSE]
    lambdas <- lambdas[ord]
    type <- type[ord]
    sizes <- sizes[ord]
    if (keep_own) {
        # Keep the exact own-history-only endpoint if its support also
        # occurs at a finite penalty. The full endpoint wins if identical.
        own_only <- sizes == sum(fixed) & type != "continuous full"
        D[!fixed, own_only] <- 0
        type[own_only] <- "own lags only"
        lambdas[own_only] <- Inf
    }
    if (path_only) return(list(multipliers = D, path = data.frame(
        n_selected = sizes, candidate_type = type, lambda = lambdas)))
    draw_ids <- .gls_general_draw_indices(chain_ids, cfg$dss_validation_draws,
        method_seed("general DSS validation draws", signal, cfg))
    if (!is.null(disk_fit)) {
        fit <- NULL
        fit <- .gls_general_draw_view(disk_fit, draw_ids, .gls_general_prediction_fields)
        draw_ids <- seq_along(draw_ids)
    }
    seed <- method_seed("general DSS validation CRN", signal, cfg)
    losses <- vapply(seq_len(ncol(D)), function(j)
        validation_general_loss(fit, Xall, Qall, Y, validation, D[, j], draw_ids, seed, cfg, criterion),
        numeric(length(validation)))
    dim(losses) <- c(length(validation), ncol(D))
    choice <- gls_dss_one_se(losses, sizes)
    loss <- choice$loss
    full <- loss[which(type == "continuous full")]
    pick <- choice$pick
    rel <- (loss - full)/max(full, 1e-12)
    path <- data.frame(signal = signal, candidate = seq_len(ncol(D)), candidate_type = type, lambda = lambdas, n_selected = sizes,
        validation_loss = loss, criterion = criterion, paired_se = choice$paired_se, relative_validation_degradation = rel, predictive_tolerance = cfg$dss_predictive_tolerance,
        chosen = seq_len(ncol(D)) == pick)
    list(d = D[, pick], selected = support[, pick], path = path, full_validation_loss = full, validation_loss = loss[pick],
        relative_validation_degradation = rel[pick])
}

basic_convergence <- function(fit, signal, cfg = CFG) {
    monitor_discount <- !is.null(fit$discount) && all(is.finite(fit$discount))
    n_parameters <- sum(ncol(fit$baseline_center), ncol(fit$baseline_global_scale), ncol(fit$B), monitor_discount, 2L, !is.null(fit$chi), !is.null(fit$nb_size),
        ncol(fit$alpha), prod(dim(fit$gamma)[2:3]), ncol(fit$amplitude), ncol(fit$theta_average))
    parameters <- types <- character(n_parameters)
    rhats <- esses <- tails <- rep(NA_real_, n_parameters)
    pos <- 0L
    tau_is_fixed <- !is.null(fit$control$fixed_tau)
    chain_indices <- split(seq_along(fit$chain_id), fit$chain_id)
    add_vector <- function(name, type, value) {
        pos <<- pos + 1L
        parameters[pos] <<- name
        types[pos] <<- type
        if (tau_is_fixed && name == "tau") return(invisible(NULL))
        mat <- do.call(cbind, lapply(chain_indices, function(rows) value[rows]))
        stat <- .gls_rank_diagnostics(mat)
        rhats[pos] <<- stat[1]
        esses[pos] <<- stat[2]
        tails[pos] <<- stat[3]
    }
    add_matrix <- function(x, type, labels) for (j in seq_len(ncol(x))) add_vector(labels[j], type, x[, j])
    if (!is.null(fit$B)) add_matrix(fit$B, "static_propagation", paste0("B[", fit$pairs$pair, "]"))
    if (monitor_discount) add_vector("discount", "discount", fit$discount)
    add_vector("tau", if (tau_is_fixed) "tau_fixed" else "tau", fit$tau)
    if (!is.null(fit$chi)) add_vector("chi", "chi", fit$chi)
    if (!is.null(fit$nb_size)) add_vector("nb_size", "nb_size", fit$nb_size)
    add_vector("network_RMS", "network_RMS", fit$network_rms)
    for (field in c("baseline_center", "baseline_global_scale")) {
        draws <- fit[[field]]
        if (!is.null(draws)) add_matrix(draws, field, paste0(field, "[", seq_len(ncol(draws)), "]"))
    }
    add_matrix(fit$alpha, "alpha", paste0("alpha[e", seq_len(ncol(fit$alpha)), "]"))
    if (dim(fit$gamma)[3L]) {
        for (a in seq_len(dim(fit$gamma)[2L])) for (j in seq_len(dim(fit$gamma)[3L])) add_vector(sprintf("gamma[e%d,h%d]",
            a, j), "Fourier_gamma", fit$gamma[, a, j])
    }
    pair_names <- fit$pairs$pair
    add_matrix(fit$amplitude, "trajectory_amplitude", paste0("amplitude[", pair_names, "]"))
    add_matrix(fit$theta_average, "mean_theta", paste0("mean_theta[", pair_names, "]"))
    out <- data.frame(signal = signal, ParameterType = types, Parameter = parameters,
        SplitRhat = rhats, ESS = esses, TailESS = tails,
        PassRhat = is.finite(rhats) & rhats <= cfg$mcmc_rhat_threshold,
        PassESS = is.finite(esses) & esses >= cfg$mcmc_ess_threshold)
    .gls_discount_summary(out, fit, cfg)
}

