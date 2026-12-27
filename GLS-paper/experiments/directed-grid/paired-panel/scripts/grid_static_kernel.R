# A rank-zero model has one Gaussian coefficient per pair. There is no latent
# state, discount or covariance-dependent reference correction in this model.
grid_study_chain_kernel <- function() {
  kernel <- function(Y, X, Q, pairs, Fg, means, signal, chain_id, cfg, draw_store = NULL) {
    start <- Sys.time()
    set.seed(.gls_study_seed("MCMC", paste(signal, chain_id), cfg))
    TT <- nrow(Y)
    k <- ncol(Y)
    P <- nrow(pairs)
    pQ <- ncol(Q)
    Z <- cbind(1, Q, X)
    p <- ncol(Z)
    seasons <- 1L + seq_len(pQ)
    network <- 1L + pQ + seq_len(k)
    # Each target shares exactly the same design; cache its unique column
    # products so all weighted Gram matrices can be formed in one BLAS call.
    triangle <- which(upper.tri(matrix(0, p, p), diag = TRUE), arr.ind = TRUE)
    products <- Z[, triangle[, 1L], drop = FALSE] * Z[, triangle[, 2L], drop = FALSE]
    upper_index <- triangle[, 1L] + (triangle[, 2L] - 1L) * p
    lower_index <- triangle[, 2L] + (triangle[, 1L] - 1L) * p
    pair_index <- matrix(NA_integer_, k, k)
    pair_index[cbind(pairs$source, pairs$target)] <- seq_len(P)
    stopifnot(!anyNA(pair_index), P == k*k)
    init <- .gls_study_initial_static_fit(Y, X, Q, pairs, cfg)
    theta <- init$theta_bar
    adaptive <- identical(cfg$baseline_pooling,"adaptive")
    if (adaptive) {
      pooling <- .gls_pooling_initial(Y)
      hierarchical <- pQ > 0L && (is.null(cfg$seasonal_pooling) || identical(cfg$seasonal_pooling, "hierarchical"))
      shared <- pQ > 0L && identical(cfg$seasonal_pooling, "shared")
      if (shared) init$gamma[,] <- 0
    }
    coef <- rbind(init$alpha, t(init$gamma), matrix(theta[pair_index], k, k))
    active <- if (adaptive && shared) c(1L,network) else seq_len(p)
    fixed <- cfg$shrinkage_spec %in% c("graph_laplace_fixed_tau", "graph_laplace_tau1")
    u_tau <- if (fixed) cfg$fixed_tau^2 else 0.05^2
    nu_tau <- if (fixed) NA_real_ else rinvgamma(1L, 0.5, 1/cfg$tau_prior_scale^2)
    u_local <- rep(1, P)
    nu_local <- rinvgamma(P, 0.5, 1)
    chi <- rep(1/cfg$chi_rate, ncol(Fg))
    g <- .gls_study_affinity_from_chi(Fg, chi)
    chi_log_sd <- log(cfg$chi_proposal_sd)
    scale_log_sd <- log(cfg$scale_move_initial_sd)
    scale_accept <- scale_propose <- scale_total_jump <- chi_accept <- chi_propose <- 0
    sample_size <- !is.null(cfg$nb_size_prior)
    if (sample_size) {
      tail_counts <- .gls_nb_tail(Y, cfg$backend)
      log_size <- .gls_initial_log_size(cfg$nb_size_prior, chain_id)
    }
    r_nb <- if (sample_size) exp(log_size) else .gls_study_choose_r_nb_time(Y, cfg)
    RNB <- matrix(r_nb, TT, k)
    h <- as.numeric(Y + RNB)
    log_shape <- log(RNB)
    kappa <- (Y - RNB)/2
    prior_common <- c(1/cfg$alpha_prior_sd^2, rep(1/cfg$season_prior_sd^2, pQ))
    intercept_rhs <- prior_common[1L] * log(means)
    n_saved <- floor((cfg$n_iter - cfg$burn_mcmc)/cfg$thin)
    buffer <- .gls_draw_buffer(draw_store, chain_id, n_saved)
    cap <- buffer$capacity
    slot <- 0L
    disk <- !is.null(buffer$directory)
    alpha_draw <- matrix(0, cap, k)
    gamma_draw <- array(0, c(cap, k, pQ))
    theta_draw <- lambda_draw <- matrix(0, cap, P)
    chi_draw <- matrix(0, cap, ncol(Fg))
    tau_draw <- rms_draw <- numeric(cap)
    if (sample_size) size_draw <- numeric(cap)
    # gls_load_draws uses a common rank-one storage schema. The explicit
    # zeros give exactly theta(t)=theta_bar even in shared downstream code.
    if (adaptive) {
      centers <- matrix(0,cap,1L+hierarchical*pQ)
      global_scales <- matrix(0,cap,1L+hierarchical*pQ)
    }
    arrays <- function() {
      draws <- list(alpha = alpha_draw, gamma = gamma_draw,
      theta_bar = theta_draw, L = array(0, c(cap, P, 1L)),
      beta_path = array(0, c(cap, TT + 1L, 1L)), final_beta = matrix(0, cap, 1L),
      amplitude = abs(theta_draw), theta_average = theta_draw,
      lambda_pair = lambda_draw, tau = tau_draw, chi = chi_draw,
      discount = rep(NA_real_, cap),
      discount_probability = matrix(NA_real_, cap, length(cfg$discount_grid)),
      network_rms = rms_draw, ref_m_T = matrix(0, cap, 1L), ref_C_T = array(0, c(cap, 1L, 1L)))
      if (adaptive) {
        draws$baseline_center <- centers
        draws$baseline_global_scale <- global_scales
      }
      if (sample_size) draws$nb_size <- size_draw
      draws
    }
    resume <- if (is.null(draw_store$checkpoint_dir)) list(iteration = 0L, elapsed = 0) else
      .gls_study_restart(draw_store, chain_id, environment())
    if (!is.null(resume$lock)) on.exit(filelock::unlock(resume$lock), add = TRUE)
    if (!is.null(resume$result)) return(resume$result)
    state_names <- c("coef", "theta",
      "u_local", "u_tau", "nu_local", "nu_tau", "g", "chi", "chi_log_sd",
      "chi_accept", "chi_propose", "scale_log_sd", "scale_accept", "scale_propose",
      "scale_total_jump", if (adaptive) "pooling", if (sample_size) "log_size")
    for (iter in seq.int(resume$iteration + 1L, cfg$n_iter)) {
      eta <- Z %*% coef
      if (sample_size) {
        log_size <- .gls_log_size_step(log_size, as.numeric(Y), exp(as.numeric(eta)), cfg$nb_size_prior,
          tail_counts = tail_counts)
        h <- as.numeric(Y + exp(log_size))
        kappa <- (Y - exp(log_size))/2
        log_shape <- log_size
      }
      zeta <- as.numeric(eta - log_shape)
      omega <- matrix(pmax(BayesLogit::rpg(length(zeta), h, zeta), 1e-10), TT, k)
      gram <- crossprod(products, omega)
      weighted <- kappa + omega * log_shape
      if (adaptive) {
        pooling <- .gls_pooling_update(pooling,coef[1L,])
        if (shared) {
          common <- .gls_shared_calendar_draw(weighted/omega, omega, Q,
            Z %*% coef, 0, coef[1L,], t(coef[seasons,,drop=FALSE]), pooling, 1, cfg$season_prior_sd)
          pooling$mean <- common$mean
          coef[1L,] <- common$alpha
          coef[seasons,] <- t(common$gamma)
          weighted <- weighted - omega * (Q %*% coef[seasons,,drop=FALSE])
        }
        if (hierarchical) pooling <- .gls_calendar_update(pooling,
          t(coef[seasons,,drop=FALSE]), cfg$season_prior_sd)
        intercept_rhs <- as.numeric(pooling$precision) * pooling$mean
        if (hierarchical) {
          prior_common[seasons] <- 1/pooling$calendar_variance
          weighted_rhs <- prior_common[seasons] * pooling$calendar_mean
        }
      }
      rhs <- crossprod(Z, weighted)
      rhs[1L, ] <- rhs[1L, ] + intercept_rhs
      if (adaptive && hierarchical) rhs[seasons, ] <- rhs[seasons, ,drop=FALSE] + weighted_rhs
      inv_lambda2 <- 1/pmax(u_tau * u_local * g^2, 1e-14)
      precision <- matrix(0, p, p)
      for (a in seq_len(k)) {
        precision[upper_index] <- precision[lower_index] <- gram[, a]
        diag(precision) <- diag(precision) + c(prior_common, inv_lambda2[pair_index[, a]])
        if (adaptive) precision[1L,1L] <- gram[1L,a] + pooling$precision[a,1L]
        coef[active, a] <- .gls_pcn_precision(precision[active,active,drop=FALSE],
          rhs[active,a],coef[active,a],1)
      }
      theta[pair_index] <- coef[network, , drop = FALSE]
      S <- theta^2
      for (sub in seq_len(cfg$shrinkage_substeps)) {
        u_local <- clamp(rinvgamma(P, .gls_study_local_scale_shape(0L),
          1/nu_local + S/(2*u_tau*g^2)), 1e-12, 1e12)
        nu_local <- clamp(rinvgamma(P, 1, 1 + 1/u_local), 1e-12, 1e12)
        if (!fixed) {
          u_tau <- clamp(rinvgamma(1L, .gls_study_global_scale_shape(0L, P),
            1/nu_tau + 0.5*sum(S/(u_local*g^2))), 1e-12, 1e6)
          nu_tau <- clamp(rinvgamma(1L, 1, 1/cfg$tau_prior_scale^2 + 1/u_tau), 1e-12, 1e12)
        }
      }
      if (!fixed) {
        move <- .gls_study_joint_scale_move(u_tau, u_local, cfg$tau_prior_scale,
          exp(scale_log_sd), cfg$scale_move_steps, cfg)
        u_tau <- move$u_tau
        u_local <- move$u_local
        scale_accept <- scale_accept + move$accepted
        scale_propose <- scale_propose + cfg$scale_move_steps
        scale_total_jump <- scale_total_jump + move$total_jump
        if (iter <= cfg$burn_mcmc && identical(cfg$scale_move_method, "random_walk")) {
          gain <- cfg$scale_move_adapt_rate/sqrt(iter)
          scale_log_sd <- clamp(scale_log_sd + gain*(move$accepted/cfg$scale_move_steps -
            cfg$scale_move_target_acceptance), log(cfg$scale_move_min_sd), log(cfg$scale_move_max_sd))
        }
      }
      nu_local <- clamp(rinvgamma(P, 1, 1 + 1/u_local), 1e-12, 1e12)
      if (!fixed)
        nu_tau <- clamp(rinvgamma(1L, 1, 1/cfg$tau_prior_scale^2 + 1/u_tau), 1e-12, 1e12)
      chi_move <- .gls_study_update_chi(chi, Fg, S, u_local, u_tau, exp(chi_log_sd), cfg, qdim = 1L)
      chi <- chi_move$chi
      g <- .gls_study_affinity_from_chi(Fg, chi)
      chi_accept <- chi_accept + chi_move$accepted
      chi_propose <- chi_propose + chi_move$proposed
      if (iter <= cfg$burn_mcmc && chi_move$proposed) {
        chi_log_sd <- clamp(chi_log_sd + cfg$chi_adapt_rate/sqrt(iter)*
          (chi_move$accepted - cfg$chi_target_acceptance), log(.002), log(.5))
      }
      if (iter > cfg$burn_mcmc && (iter - cfg$burn_mcmc) %% cfg$thin == 0L) {
        slot <- slot + 1L
        if (sample_size) size_draw[slot] <- exp(log_size)
        alpha_draw[slot, ] <- coef[1L, ]
        gamma_draw[slot, , ] <- t(coef[seasons, , drop = FALSE])
        if (adaptive) {
          centers[slot,] <- c(pooling$mean,pooling$calendar_mean)
          global_scales[slot,] <- c(exp(pooling$log_global),sqrt(as.numeric(pooling$calendar_variance)))
        }
        theta_draw[slot, ] <- theta
        lambda_draw[slot, ] <- sqrt(u_tau*u_local)*g
        tau_draw[slot] <- sqrt(u_tau)
        chi_draw[slot, ] <- chi
        rms_draw[slot] <- sqrt(mean((X %*% coef[network, , drop = FALSE])^2))
        if (disk && (slot == cap || n_saved == (iter - cfg$burn_mcmc)/cfg$thin)) {
          buffer <- .gls_write_draw_chunk(buffer, arrays(), slot, iter)
          slot <- 0L
        }
      }
      if (!is.null(resume$path) && iter < cfg$n_iter &&
          iter %% draw_store$checkpoint_every == 0L) {
        if (slot > 0L) {
          buffer <- .gls_write_draw_chunk(buffer, arrays(), slot, iter - (iter - cfg$burn_mcmc) %% cfg$thin)
          slot <- 0L
        }
        .gls_study_checkpoint(resume, iter, state_names, environment())
      }
      if (iter == 1L || iter %% cfg$progress_every == 0L || iter == cfg$n_iter)
        progress_with_eta(sprintf("Static GLS chain=%d", chain_id), iter, cfg$n_iter, start)
    }
    draws <- if (disk) list(draw_chunks = .gls_draw_chunks(buffer)) else arrays()
    metadata <- list(chain_id = chain_id, r_nb_t = if (!sample_size) r_nb, static_acceptance = 1,
      static_pcn_final_step = NA_real_, chi_acceptance = chi_accept/max(chi_propose, 1L),
      scale_acceptance = if (fixed) NA_real_ else scale_accept/max(scale_propose, 1L),
      scale_mean_abs_log_jump = if (fixed) NA_real_ else scale_total_jump/max(scale_accept, 1L),
      interweave_acceptance = NA_real_, interweave_mean_abs_log_jump = NA_real_,
      interweave_final_sd = NA_real_, initial_theta_bar = init$theta_bar,
      elapsed = resume$elapsed + as.numeric(difftime(Sys.time(), start, units = "secs")))
    result <- .gls_study_merge_chain_draws(draws, metadata)
    if (!is.null(resume$path))
      .gls_study_checkpoint(resume, cfg$n_iter, state_names, environment(), result)
    result
  }
  environment(kernel) <- asNamespace("bdynets")
  kernel
}
