# Resolve the likelihood once. The stored prior is the single source of truth
# for fitting, prediction, parallel workers and checkpoint identities.
.gls_count_options <- function(settings) {
  if ("likelihood" %in% names(settings)) {
    family <- settings$likelihood
    if (!identical(family, "nb") && !identical(family, "poisson"))
      stop("likelihood must be 'poisson' or 'nb'.", call. = FALSE)
    if (!"nb_size_prior" %in% names(settings)) {
      settings["nb_size_prior"] <- list(if (family == "nb") "kowal" else NULL)
    } else if ((family == "nb") == is.null(settings$nb_size_prior)) {
      stop("likelihood conflicts with nb_size_prior.", call. = FALSE)
    }
    settings$likelihood <- NULL
  }
  if (is.character(settings$nb_size_prior) && !"dss_weight" %in% names(settings))
    settings$dss_weight <- "fisher"
  settings
}

.gls_validate_size_prior <- function(prior) {
  if (is.null(prior) || identical(prior, "kowal") || identical(prior, "epinow2"))
    return(invisible(prior))
  if (!is.numeric(prior) || !is.null(dim(prior)) || length(prior) != 2L ||
      !setequal(names(prior), c("median", "log_sd")) ||
      any(!is.finite(prior) | prior <= 0))
    stop("nb_size_prior must be NULL, 'kowal', 'epinow2' or a positive named vector c(median = ..., log_sd = ...).",
         call. = FALSE)
  invisible(prior)
}

#' Configure a GLS analysis
#'
#' `gls_control()` collects simulation, sampler, shrinkage, DSS, and prediction
#' settings. The `smoke` and `quick` profiles are workflow checks; they are not
#' inferential recommendations.
#'
#' @details The default propagation coefficient is `B + L * beta_t`.
#' For [gls_fit_general()], `likelihood = "poisson"` (default) uses finite
#' working sizes in training and Poisson forecasts. `likelihood = "nb"`
#' samples a common size r before each Polya-Gamma update and saves it as
#' `nb_size`. Its variance function is mu + mu^2/r. The default NB prior
#' `nb_size_prior = "kowal"` is half-Cauchy(0, 10) on r. The alternative
#' `"epinow2"` is half-normal with scale 0.25 on 1/sqrt(r).
#' The resolved control stores the prior alone. NULL means Poisson. Supplying
#' a prior directly selects NB. Positive `c(median = ..., log_sd = ...)`
#' vectors retain the previous lognormal prior and intensity weighting.
#' The older [gls_fit()] interface supports Poisson only.
#'
#' For either named prior `dss_weight = "fisher"` uses mu/(1 + mu/r) with
#' the size from the same draw. For Poisson this reduces to mu. The
#' `"intensity"` option always uses mu and `"equal"` uses unit weights.
#' Numerical bounds apply to the log mean before computing weights.
#'
#' `static_network = FALSE` removes `B`. `dynamic_loading_scale = 0.25`
#' fixes the loading prior standard deviation relative to the static coefficient,
#' sharing each pair's global-local scale. This is not an effect-size bound.
#' `factor_evolution = "discount"` uses a deterministic Poisson Laplace reference
#' covariance with initial mean zero and variance one. `discount_grid` contains
#' distinct values strictly between zero and one; `discount_prior` gives positive
#' prior weights (uniform when only the grid is supplied). The discount is constant
#' within a draw and sampled on the grid. `discount_tau_scale = 1` is the global
#' half-Cauchy scale for discount fits. `factor_evolution = "unit"` restores unit
#' innovations; combine with `static_network = FALSE` for the legacy model.
#' The implementation supports rank one and fixed graph affinities. Online
#' assimilation uses one Polya-Gamma sweep per observation and is approximate.
#' In general fits, `discount_update = "collapsed"` integrates the factor path
#' out of the augmented Gaussian likelihood when sampling the discount, then
#' draws the path by FFBS. For vanilla fits the default `"conditional"` samples the discount
#' given the current path. Both updates use the configured grid and prior.
#' In [gls_fit()] and [gls_fit_general()], `hybrid_sampler = TRUE` adds
#' partial transport of the free global scale and, when learned, graph
#' coefficient, followed by a joint refresh of selected local scales and
#' coefficients. The prior and affinity model are unchanged. Set
#' `hybrid_sampler = FALSE` to recover the previous sweep. The separate
#' study and static engines retain their own samplers. Chain metadata give
#' hybrid acceptance rates and counts of local refreshes.
#' With collapsed discount sampling and the hybrid sampler off,
#' `local_prior_refresh = TRUE` separately proposes new edge
#' coefficients and local scales from their joint prior. It uses the count
#' likelihood for each target and corrects for the shared factor covariance.
#' In general fits with an estimated global scale, `global_scale_interweave = TRUE`
#' adds a slice update for the scale with standardized coefficients fixed.
#' It moves all static effects and loadings together with the scale, using the
#' count likelihood and a correction for the factor-path density.
#' `global_scale_transport = TRUE` additionally integrates the lag coefficients
#' out of the Pólya–Gamma likelihood during a global-scale slice update and
#' transports them through their conditional Gaussian distributions. The
#' proposal is corrected for the factor path. Its frequency depends only on
#' the number of training rows and the size of the largest target dictionary.
#' The simplified Pooled GLS working model retains its historical option.
#' For the model with common and graph AR effects see [gls_fit_adaptive()].
#' In [gls_fit_general()], `baseline_pooling = "adaptive"` gives the series
#' intercepts a common center with
#' regularized global-local shrinkage of series deviations. Series-specific slopes share a learned mean and variance for each covariate. The hierarchical default uses a normal mean and inverse-gamma variance (shape 2, scale season_prior_sd squared divided by 16). Explicit seasonal_pooling values "shared" and "independent" are for sensitivity analyses only.
#' With the default independent priors, the intercept centers are the logs
#' of the supplied or training-based series means.
#' General fits use the Simulation 1 target-block/pCN coefficient proposal.
#' `reference_backend = "native"` uses the compiled rank-one reference filter;
#' `"R"` retains the original bracketed R solver for numerical comparisons.
#' Both retain the full covariance MH correction. This does not change
#' Simulation 1's separate reference update or numerical limits.
#' `static_target_block_size` controls the number of target series per block;
#' `static_pcn_initial_step` is adapted only during `burn_mcmc`, then frozen.
#' `initialization = "baseline"` starts at training means with nonzero loadings;
#' `"full_glm"` uses unrestricted-GLM baseline/static starting values.
#' `initial_tau` is a starting value, not the global-scale prior.
#' In [gls_fit_general()], set `fixed_tau` to a positive value to hold
#' the global shrinkage scale constant while sampling the local scales.
#' The default, `NULL`, estimates the global scale.
#' For general fits, `affinity_model = "graph_laplace"` learns the strength
#' of a standardized Graph-Laplace correlation score over the supplied
#' candidate pairs. `graph_laplace_rho0` sets the edge-graph correlation
#' construction. The positive strength `chi` has a Gamma prior with
#' `chi_shape` and `chi_rate`, and its log-scale proposal starts at
#' `chi_proposal_sd` with `chi_adapt_rate` and `chi_target_acceptance`
#' controlling warmup adaptation. The default `affinity_model = "fixed"`
#' uses the candidate table's fixed weights.
#' `interweave_steps` enables joint loading and factor rescaling, with a
#' proposal standard deviation adapted during warmup from
#' `interweave_initial_sd`. The default is a random-walk scale move and
#' zero rescaling steps.
#' In general fits with a static network, \code{factor_shift = TRUE} translates
#' the factor path and compensates the static coefficients once per iteration.
#' The conditional Gaussian proposal includes the time-zero prior and retains
#' the reference covariance correction. The default is \code{FALSE}.
#' For general hybrid fits with a static network, \code{local_scale_transport = TRUE}
#' adds a PG update that integrates out each target's static coefficients and
#' loadings when proposing local scales, then transports the coefficients and
#' corrects for the factor reference density. It also updates free global and
#' graph scales at fixed edge variances. The default is \code{FALSE}.
#' General fits record per-iteration counts and step sizes in
#' `coefficient_trace`, and stop on a failed startup movement/stability check.
#' `progress_every` is the iteration interval for chain progress messages.
#' Set it to zero to disable these messages.
#' `backend = "cpp"` (default) uses shared rank-one FFBS. General fits also
#' use compiled DSS Gram matrices, rolling prediction and the grouped NB
#' size likelihood. Use `backend = "R"` for the comparison implementations.
#' The separate `reference_backend` selects the native C or R reference
#' filter. The R reference uses the stepwise forecast loop.
#' Small floating-point differences can change later seeded trajectories.
#'
#' @param profile One of `"default"`, `"quick"`, or `"smoke"`.
#' @details The default `selection = "amplitude"` uses [gls_screen()] with
#'   `delta_A = 0.01` and `c_A = 0.5` for structural summaries. Set
#'   `selection = "dss"` to also fit the sparse projection in bundled workflows.
#' @param ... Named settings replacing profile defaults. For each chain,
#'   `n_iter` counts all iterations, including the first `burn_mcmc` warmup
#'   iterations. The default profile uses `n_iter = 17000`,
#'   `burn_mcmc = 2000`, and `thin = 1`, retaining all 15,000
#'   post-warmup draws per chain.
#' @param discount_range Two increasing endpoints strictly between zero and one.
#'   The sampler uses ten equally spaced values including both endpoints.
#'   The default gives 0.90, 0.91, ..., 0.99.
#' @param discount_grid Optional vector of distinct discount values strictly
#'   between zero and one. Supply either the exact grid or the range. A
#'   one-point grid fixes the discount. The prior puts equal mass on each point
#'   unless `discount_prior` is supplied.
#' @return A validated list of GLS settings.
#' @export
#' @examples
#' ctrl <- gls_control("smoke", n_iter = 40, burn_mcmc = 20)
#' ctrl$n_iter
#' gls_control(discount_range = c(0.85, 0.98))$discount_grid
#' gls_control(discount_grid = c(0.85, 0.90, 0.97))$discount_prior
gls_control <- function(profile = c("default", "quick", "smoke"), ...,
                        discount_range = c(0.90, 0.99), discount_grid = NULL) {
  profile <- match.arg(profile)
  if (!missing(discount_range) && !is.null(discount_grid))
    stop("Supply either discount_range or discount_grid.", call. = FALSE)
  if (is.null(discount_grid)) {
    if (!is.numeric(discount_range) || !is.null(dim(discount_range)) ||
        length(discount_range) != 2L || any(!is.finite(discount_range)) ||
        discount_range[1L] <= 0 || discount_range[2L] >= 1 || discount_range[1L] >= discount_range[2L])
      stop("discount_range must give two increasing endpoints strictly between zero and one.", call. = FALSE)
    # Preserve the exact decimal grid used by the published Study 1 protocol.
    discount_grid <- if (all(discount_range == c(0.90, 0.99))) (90:99) / 100 else
      seq(discount_range[1L], discount_range[2L], length.out = 10L)
  }
  cfg <- list(
    seed = 20260904L,
    grid_side = 3L,
    n_long_pairs = if (profile == "smoke") 2L else 8L,
    expected_active_pairs = 48L,
    long_heterogeneity = c(0.70, 0.85, 1.00, 1.15, 1.30),
    factor_dim = 1L,
    backend = "cpp",
    static_network = TRUE,
    dynamic_loading_scale = 0.25,
    factor_evolution = "discount",
    discount_grid = discount_grid,
    discount_prior = rep(1 / length(discount_grid), length(discount_grid)),
    discount_tau_scale = 1,
    engine_version = "static-dynamic-blocked-fast-0.5.1-shared-ffbs-1",
    self_effect = 0.10,
    local_network_effect = 0.08,
    x_scale = 0.50,
    dgp_spectral_radius_limit = 0.90,
    target_mean_min = 12,
    target_mean_max = 20,
    time_trend_log_change = log(1.40),
    trend_prior_sd = 1,
    season_prior_sd = 1,
    seasonal_cycles = 6,
    seasonal_log_amplitude = log(1.80),
    seasonal_prior_sd = 1,
    simulation_burn = if (profile == "smoke") 100L else 500L,
    n_total = switch(profile, smoke = 160L, quick = 600L, default = 1800L),
    train_fraction = 2 / 3,
    validation_fraction = 1 / 6,
    calibration_iterations = if (profile == "smoke") 2L else 5L,
    calibration_length = switch(profile, smoke = 200L, quick = 600L,
                                default = 1200L),
    calibration_damping = 0.60,
    maximum_rate = 1e5,
    r_nb_epsilon = 0.05,
    r_nb_quantile = 0.99,
    r_nb_min = 25L,
    r_nb_max = 5000L,
    r_nb_round_to = 25L,
    n_iter = switch(profile, smoke = 80L, quick = 500L, default = 17000L),
    burn_mcmc = switch(profile, smoke = 40L, quick = 250L, default = 2000L),
    thin = 1L,
    n_chains = if (profile == "smoke") 2L else 3L,
    parallel_chains = profile != "smoke",
    mcmc_rhat_threshold = 1.01,
    mcmc_ess_threshold = 400,
    progress_every = switch(profile, smoke = 40L, quick = 175L, default = 300L),
    predictive_draws = switch(profile, smoke = 25L, quick = 150L, default = 800L),
    tau_prior_multiplier = 5,
    tau_prior_min_scale = 1e-6,
    tau_initial_floor = 1e-5,
    shrinkage_substeps = 5L,
    state_block_substeps = 2L,
    scale_move_steps = 4L,
    scale_move_initial_sd = 0.10,
    scale_move_target_acceptance = 0.35,
    scale_move_adapt_rate = 0.15,
    scale_move_min_sd = 5e-4,
    scale_move_max_sd = 0.30,
    alpha_prior_sd = 3,
    static_prior_sd = 1,
    affinity_decay = 0.85,
    affinity_floor = 0.04,
    selection = "amplitude",
    delta_A = 0.01,
    c_A = 0.50,
    pip_cutoff = 0.50,
    dss_weight = "intensity",
    dss_n_lambda = if (profile == "smoke") 12L else 100L,
    dss_lambda_min_ratio = 1e-4,
    dss_predictive_tolerance = 0.005,
    dss_validation_draws = switch(profile, smoke = 25L, quick = 75L,
                                  default = 150L),
    dss_common_kappa = TRUE,
    dss_include_zero_model = TRUE,
    dss_skip_duplicate_supports = TRUE,
    dss_early_stop = TRUE,
    dss_zero_tolerance = 1e-8,
    dss_max_draws = switch(profile, smoke = 25L, quick = 120L, default = 600L),
    interval_level = 0.95
  )
  cfg <- c(cfg, .gls_general_sampler_defaults(profile))
  replacements <- list(...)
  if (length(replacements) &&
      (is.null(names(replacements)) || any(!nzchar(names(replacements))))) {
    stop("All replacement control settings must be named.", call. = FALSE)
  }
  if ("pip_cutoff" %in% names(replacements)) {
    if ("c_A" %in% names(replacements) && !identical(replacements$c_A, replacements$pip_cutoff))
      stop("c_A and legacy pip_cutoff disagree.", call. = FALSE)
    replacements$c_A <- replacements$pip_cutoff
  }
  replacements <- .gls_count_options(replacements)
  unknown <- setdiff(names(replacements), c(names(cfg), "baseline_pooling", "seasonal_pooling",
                                            "nb_size_prior"))
  if (length(unknown)) {
    stop("Unknown control setting(s): ", paste(unknown, collapse = ", "),
         call. = FALSE)
  }
  cfg[names(replacements)] <- replacements
  if (identical(cfg$baseline_pooling, "adaptive") && identical(cfg$factor_evolution, "discount") &&
      !"discount_update" %in% names(replacements)) cfg$discount_update <- "collapsed"
  .validate_gls_control(cfg)
}

.gls_general_sampler_defaults <- function(profile = "default") {
  list(
    reference_backend = "native",
    discount_update = "conditional",
    hybrid_sampler = TRUE,
    local_prior_refresh = FALSE,
    global_scale_interweave = FALSE,
    global_scale_transport = FALSE,
    factor_shift = FALSE,
    local_scale_transport = FALSE,
    static_target_block_size = if (profile == "smoke") 1L else 4L,
    static_pcn_initial_step = if (profile == "smoke") 0.20 else 0.80,
    static_pcn_target_acceptance = 0.25,
    static_pcn_adapt_rate = 0.20,
    static_pcn_min_step = 0.002,
    static_pcn_max_step = 0.99,
    initialization = "baseline",
    initial_loading_sd = 0.01,
    initial_tau = 0.05,
    startup_check_iteration = switch(profile, smoke = 5L, quick = 40L, 100L),
    startup_min_static_acceptance = 0.005,
    startup_min_static_accepts = 1L,
    startup_beta_abs_limit = 100,
    fixed_tau = NULL,
    affinity_model = "fixed",
    graph_laplace_rho0 = 0.90,
    chi_shape = 1,
    chi_rate = 1,
    chi_proposal_sd = 0.08,
    chi_adapt_rate = 0.10,
    chi_target_acceptance = 0.30,
    interweave_steps = 0L,
    interweave_initial_sd = 0.02,
    interweave_target_acceptance = 0.30,
    interweave_adapt_rate = 0.10,
    interweave_min_sd = 5e-4,
    interweave_max_sd = 0.20
  )
}

.gls_check_screen <- function(delta_A, c_A) {
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!scalar(delta_A) || delta_A <= 0 || !scalar(c_A) || c_A <= 0 || c_A >= 1)
    stop("Require delta_A > 0 and 0 < c_A < 1.", call. = FALSE)
}

.gls_selection_control <- function(cfg) {
  if (is.null(cfg$selection)) cfg$selection <- "amplitude"
  if (is.null(cfg$c_A)) cfg$c_A <- if (is.null(cfg$pip_cutoff)) 0.5 else cfg$pip_cutoff
  if (!is.null(cfg$pip_cutoff)) cfg$pip_cutoff <- cfg$c_A
  if (!identical(cfg$selection, "amplitude") && !identical(cfg$selection, "dss"))
    stop("selection must be 'amplitude' or 'dss'.", call. = FALSE)
  .gls_check_screen(cfg$delta_A, cfg$c_A)
  cfg
}

.validate_gls_control <- function(cfg) {
  cfg <- .gls_selection_control(cfg)
  if (!is.null(cfg$seasonal_pooling) && (!identical(cfg$baseline_pooling, "adaptive") ||
      !any(vapply(c("hierarchical", "independent", "shared"),
          function(mode) identical(cfg$seasonal_pooling, mode), logical(1)))))
    stop("seasonal_pooling requires adaptive intercepts and must be hierarchical, independent or shared.")
  if ("baseline_pooling" %in% names(cfg)) {
    if (!identical(cfg$baseline_pooling, "adaptive") && !identical(cfg$baseline_pooling, "independent"))
      stop("baseline_pooling must be 'adaptive' or 'independent'.", call. = FALSE)
    # Keep the control and checkpoint identity of historical independent fits.
    if (identical(cfg$baseline_pooling, "independent")) cfg$baseline_pooling <- NULL
  }
  if (is.null(cfg$backend)) cfg$backend <- "R"
  if (!is.character(cfg$backend) || length(cfg$backend) != 1L ||
      is.na(cfg$backend) || !cfg$backend %in% c("cpp", "R"))
    stop("backend must be 'cpp' or 'R'.", call. = FALSE)
  defaults <- .gls_general_sampler_defaults()
  missing <- setdiff(names(defaults), names(cfg))
  cfg[missing] <- defaults[missing]
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  .gls_validate_size_prior(cfg$nb_size_prior)
  interval <- cfg$progress_every
  if (!scalar(interval) || interval < 0 || interval != floor(interval) ||
      interval > .Machine$integer.max)
    stop("progress_every must be a nonnegative integer.", call. = FALSE)
  if (!is.character(cfg$reference_backend) || length(cfg$reference_backend) != 1L ||
      !cfg$reference_backend %in% c("native", "R"))
    stop("reference_backend must be 'native' or 'R'.", call. = FALSE)
  if (!is.character(cfg$discount_update) || length(cfg$discount_update) != 1L ||
      !cfg$discount_update %in% c("conditional", "collapsed"))
    stop("discount_update must be 'conditional' or 'collapsed'.", call. = FALSE)
  if (cfg$discount_update == "collapsed" && cfg$factor_evolution != "discount")
    stop("Collapsed discount sampling requires discount factor evolution.", call. = FALSE)
  if (!is.logical(cfg$factor_shift) || length(cfg$factor_shift) != 1L || is.na(cfg$factor_shift))
    stop("factor_shift must be TRUE or FALSE.", call. = FALSE)
  if (cfg$factor_shift && !isTRUE(cfg$static_network))
    stop("factor_shift requires a static network.", call. = FALSE)
  if (!is.logical(cfg$local_scale_transport) || length(cfg$local_scale_transport) != 1L ||
      is.na(cfg$local_scale_transport))
    stop("local_scale_transport must be TRUE or FALSE.", call. = FALSE)
  if (cfg$local_scale_transport && (!isTRUE(cfg$hybrid_sampler) || !isTRUE(cfg$static_network)))
    stop("local_scale_transport requires hybrid_sampler and a static network.", call. = FALSE)
  if (!is.logical(cfg$hybrid_sampler) || length(cfg$hybrid_sampler) != 1L ||
      is.na(cfg$hybrid_sampler))
    stop("hybrid_sampler must be TRUE or FALSE.", call. = FALSE)
  if (!is.logical(cfg$local_prior_refresh) || length(cfg$local_prior_refresh) != 1L ||
      is.na(cfg$local_prior_refresh))
    stop("local_prior_refresh must be TRUE or FALSE.", call. = FALSE)
  if (cfg$local_prior_refresh && cfg$discount_update != "collapsed")
    stop("Local prior refresh requires the collapsed discount update.", call. = FALSE)
  if (!is.logical(cfg$global_scale_interweave) || length(cfg$global_scale_interweave) != 1L ||
      is.na(cfg$global_scale_interweave))
    stop("global_scale_interweave must be TRUE or FALSE.", call. = FALSE)
  if (!is.logical(cfg$global_scale_transport) || length(cfg$global_scale_transport) != 1L ||
      is.na(cfg$global_scale_transport))
    stop("global_scale_transport must be TRUE or FALSE.", call. = FALSE)
  block_size <- cfg$static_target_block_size
  if (!is.numeric(block_size) || length(block_size) != 1L || is.na(block_size) ||
      block_size < 1 || (is.finite(block_size) && block_size != floor(block_size)))
    stop("static_target_block_size must be a positive integer or Inf.", call. = FALSE)
  step_fields <- c("static_pcn_initial_step", "static_pcn_min_step", "static_pcn_max_step")
  if (!all(vapply(cfg[step_fields], function(x) scalar(x) && x > 0 && x <= 1, logical(1L))) ||
      cfg$static_pcn_initial_step < cfg$static_pcn_min_step ||
      cfg$static_pcn_initial_step > cfg$static_pcn_max_step)
    stop("pCN steps must satisfy 0 < min <= initial <= max <= 1.", call. = FALSE)
  if (!scalar(cfg$static_pcn_target_acceptance) || cfg$static_pcn_target_acceptance <= 0 ||
      cfg$static_pcn_target_acceptance >= 1 || !scalar(cfg$static_pcn_adapt_rate) ||
      cfg$static_pcn_adapt_rate < 0)
    stop("Invalid static pCN adaptation controls.", call. = FALSE)
  fixed_tau <- cfg$fixed_tau
  if (!is.null(fixed_tau) && (!scalar(fixed_tau) || fixed_tau <= 0 ||
      !is.finite(fixed_tau^2) || fixed_tau^2 <= 0))
    stop("fixed_tau must be NULL or a positive scalar with a finite, positive square.",
      call. = FALSE)
  if (!is.character(cfg$affinity_model) || length(cfg$affinity_model) != 1L ||
      !cfg$affinity_model %in% c("fixed", "graph_laplace"))
    stop("affinity_model must be 'fixed' or 'graph_laplace'.", call. = FALSE)
  for (name in c("chi_shape", "chi_rate", "chi_proposal_sd")) {
    if (!scalar(cfg[[name]]) || cfg[[name]] <= 0)
      stop(name, " must be positive and finite.", call. = FALSE)
  }
  if (!scalar(cfg$graph_laplace_rho0) || cfg$graph_laplace_rho0 < 0 ||
      cfg$graph_laplace_rho0 > 1)
    stop("graph_laplace_rho0 must be in [0, 1].", call. = FALSE)
  if (!scalar(cfg$chi_adapt_rate) || cfg$chi_adapt_rate < 0 ||
      !scalar(cfg$chi_target_acceptance) || cfg$chi_target_acceptance <= 0 ||
      cfg$chi_target_acceptance >= 1)
    stop("Invalid chi adaptation controls.", call. = FALSE)
  if (!scalar(cfg$interweave_steps) || cfg$interweave_steps < 0 ||
      cfg$interweave_steps > .Machine$integer.max ||
      cfg$interweave_steps != floor(cfg$interweave_steps))
    stop("interweave_steps must be a nonnegative integer.", call. = FALSE)
  cfg$interweave_steps <- as.integer(cfg$interweave_steps)
  interweave_sds <- c("interweave_min_sd", "interweave_initial_sd", "interweave_max_sd")
  if (!all(vapply(cfg[interweave_sds], function(x) scalar(x) && x > 0, logical(1L))) ||
      cfg$interweave_min_sd > cfg$interweave_initial_sd ||
      cfg$interweave_initial_sd > cfg$interweave_max_sd ||
      !scalar(cfg$interweave_target_acceptance) ||
      cfg$interweave_target_acceptance <= 0 || cfg$interweave_target_acceptance >= 1 ||
      !scalar(cfg$interweave_adapt_rate) || cfg$interweave_adapt_rate < 0)
    stop("Invalid loading-factor rescaling controls.", call. = FALSE)
  if (!is.character(cfg$initialization) || length(cfg$initialization) != 1L ||
      !cfg$initialization %in% c("baseline", "full_glm"))
    stop("initialization must be 'baseline' or 'full_glm'.", call. = FALSE)
  for (name in c("initial_loading_sd", "initial_tau", "startup_beta_abs_limit"))
    if (!scalar(cfg[[name]]) || cfg[[name]] <= 0)
      stop(name, " must be positive and finite.", call. = FALSE)
  for (name in c("startup_check_iteration", "startup_min_static_accepts"))
    if (!scalar(cfg[[name]]) || cfg[[name]] != floor(cfg[[name]]) ||
        cfg[[name]] < if (name == "startup_check_iteration") 1 else 0)
      stop("Invalid ", name, ".", call. = FALSE)
  if (!scalar(cfg$startup_min_static_acceptance) || cfg$startup_min_static_acceptance < 0 ||
      cfg$startup_min_static_acceptance > 1)
    stop("startup_min_static_acceptance must be in [0,1].", call. = FALSE)
  integer_fields <- c(
    "seed", "grid_side", "n_long_pairs", "expected_active_pairs", "factor_dim", "simulation_burn",
    "n_total", "calibration_iterations", "calibration_length", "r_nb_min",
    "r_nb_max", "r_nb_round_to", "n_iter", "burn_mcmc", "thin", "n_chains",
    "progress_every", "predictive_draws", "shrinkage_substeps",
    "state_block_substeps", "scale_move_steps", "dss_n_lambda",
    "dss_validation_draws", "dss_max_draws"
  )
  for (name in integer_fields) cfg[[name]] <- as.integer(cfg[[name]])
  if (is.na(cfg$seed)) stop("seed must be coercible to an integer.", call. = FALSE)
  if (cfg$grid_side < 2L) stop("grid_side must be at least 2.", call. = FALSE)
  if (cfg$factor_dim != 1L) {
    stop("This package release supports factor_dim = 1 only.", call. = FALSE)
  }
  if (cfg$n_total < 10L) stop("n_total must be at least 10.", call. = FALSE)
  if (cfg$n_iter < 4L || cfg$burn_mcmc < 0L || cfg$burn_mcmc >= cfg$n_iter) {
    stop("Require 0 <= burn_mcmc < n_iter and n_iter >= 4.", call. = FALSE)
  }
  if (cfg$thin < 1L || cfg$n_chains < 1L) {
    stop("thin and n_chains must be positive.", call. = FALSE)
  }
  if (floor((cfg$n_iter - cfg$burn_mcmc) / cfg$thin) < 2L) {
    stop("The control must retain at least two posterior draws per chain.",
         call. = FALSE)
  }
  positive <- c(
    "factor_dim", "n_long_pairs", "expected_active_pairs", "x_scale", "target_mean_min", "target_mean_max",
    "season_prior_sd",
    "seasonal_cycles", "calibration_iterations", "calibration_length",
    "r_nb_epsilon", "r_nb_min", "r_nb_max", "r_nb_round_to",
    "predictive_draws", "shrinkage_substeps", "state_block_substeps",
    "scale_move_steps", "dss_n_lambda", "dss_validation_draws",
    "dss_max_draws"
  )
  if (any(!vapply(cfg[positive], function(x) is.finite(x) && x > 0,
                  logical(1L)))) {
    stop("Positive control settings must be finite and greater than zero.",
         call. = FALSE)
  }
  if (cfg$target_mean_max <= cfg$target_mean_min) {
    stop("target_mean_max must exceed target_mean_min.", call. = FALSE)
  }
  if (cfg$r_nb_max < cfg$r_nb_min) {
    stop("r_nb_max must not be smaller than r_nb_min.", call. = FALSE)
  }
  if (cfg$train_fraction <= 0 || cfg$validation_fraction <= 0 ||
      cfg$train_fraction + cfg$validation_fraction >= 1) {
    stop("Training and validation fractions must be positive and sum to less than one.",
         call. = FALSE)
  }
  if (!cfg$dss_weight %in% c("intensity", "equal", "fisher")) {
    stop("dss_weight must be 'intensity', 'fisher' or 'equal'.", call. = FALSE)
  }
  if (!is.logical(cfg$static_network) || length(cfg$static_network) != 1L || is.na(cfg$static_network))
    stop("static_network must be TRUE or FALSE.", call. = FALSE)
  if (length(cfg$factor_evolution) != 1L || !cfg$factor_evolution %in% c("unit", "discount"))
    stop("factor_evolution must be 'unit' or 'discount'.", call. = FALSE)
  if (length(cfg$dynamic_loading_scale) != 1L || !is.finite(cfg$dynamic_loading_scale) ||
      cfg$dynamic_loading_scale <= 0 || cfg$dynamic_loading_scale > 1)
    stop("dynamic_loading_scale must be in (0,1].", call. = FALSE)
  if (length(cfg$discount_tau_scale) != 1L || !is.finite(cfg$discount_tau_scale) || cfg$discount_tau_scale <= 0)
    stop("discount_tau_scale must be positive.", call. = FALSE)
  if (cfg$factor_evolution == "discount" && is.null(cfg$fixed_tau) &&
      (cfg$global_scale_interweave || cfg$global_scale_transport) &&
      !.gls_valid_scale_variance(cfg$discount_tau_scale))
    stop("discount_tau_scale must have a finite positive square and reciprocal for global-scale updates.",
         call. = FALSE)
  if (!is.numeric(cfg$discount_grid) || !is.null(dim(cfg$discount_grid)) ||
      !length(cfg$discount_grid) || any(!is.finite(cfg$discount_grid)) ||
      any(cfg$discount_grid <= 0 | cfg$discount_grid >= 1) || anyDuplicated(cfg$discount_grid))
    stop("discount_grid must contain distinct values strictly between zero and one.", call. = FALSE)
  if (!is.numeric(cfg$discount_prior) || length(cfg$discount_prior) != length(cfg$discount_grid) ||
      any(!is.finite(cfg$discount_prior)) || any(cfg$discount_prior <= 0))
    stop("discount_prior must give positive mass to every grid point.", call. = FALSE)
  cfg$discount_prior <- cfg$discount_prior / sum(cfg$discount_prior)
  class(cfg) <- c("gls_control", "list")
  cfg
}

# Internal fallback for migrated engine functions. Public calls always pass an
# explicit validated control object.
CFG <- gls_control("default")

.validate_gls_graph <- function(graph) {
  if (!is.list(graph) || !all(c("edges", "A", "W") %in% names(graph))) {
    stop("graph must contain edges, A, and W.", call. = FALSE)
  }
  k <- nrow(graph$edges)
  if (!is.numeric(graph$A) || !identical(dim(graph$A), c(k, k)) ||
      !is.numeric(graph$W) || !identical(dim(graph$W), c(k, k))) {
    stop("graph$A and graph$W must be square matrices matching graph$edges.",
         call. = FALSE)
  }
  if (any(!is.finite(graph$A)) || any(!is.finite(graph$W))) {
    stop("Graph matrices must be finite.", call. = FALSE)
  }
  graph
}

#' Construct the directed road-segment grid used by GLS examples
#'
#' @param side Number of nodes on each side of the square node grid.
#' @return A `gls_graph` with node and directed-edge tables, edge adjacency
#'   `A`, and row-normalized physical matrix `W`.
#' @export
gls_grid <- function(side = 3L) {
  side <- as.integer(side)
  if (length(side) != 1L || is.na(side) || side < 2L) {
    stop("side must be one integer of at least 2.", call. = FALSE)
  }
  graph <- make_directed_grid(side)
  class(graph) <- c("gls_graph", "list")
  graph
}

#' Build the GLS nonlocal candidate dictionary
#'
#' Self and one-hop physical effects are handled by static terms. This function
#' returns the remaining ordered source-target pairs and their graph affinities.
#'
#' @param graph A graph returned by [gls_grid()] or an equivalent list.
#' @param control A [gls_control()] object.
#' @return A data frame with target, source, hop distance, affinity, and labels.
#' @export
gls_pairs <- function(graph, control = gls_control()) {
  graph <- .validate_gls_graph(graph)
  control <- .validate_gls_control(control)
  make_full_pairs(graph, control)
}

#' Simulate a sparse multi-hop propagation experiment
#'
#' @param signal RMS amplitude assigned to injected two-hop effects.
#' @param side Square-grid side length.
#' @param control A [gls_control()] object.
#' @return A list containing the graph, full candidate dictionary, injected
#'   long pairs, simulated counts and truth, and train/validation/test indices.
#' @export
gls_simulate_multihop <- function(signal = 0.20, side = 3L,
                                   control = gls_control()) {
  if (length(signal) != 1L || !is.finite(signal) || signal < 0) {
    stop("signal must be one finite nonnegative number.", call. = FALSE)
  }
  control <- .validate_gls_control(control)
  control$grid_side <- as.integer(side)
  graph <- gls_grid(side)
  pairs <- make_full_pairs(graph, control)
  long_pairs <- choose_long_pairs(graph, control)
  simulation <- simulate_grid(graph, long_pairs, signal, control)
  n_train <- floor(control$n_total * control$train_fraction)
  n_validation <- floor(control$n_total * control$validation_fraction)
  split <- list(
    train = seq_len(n_train),
    validation = n_train + seq_len(n_validation),
    test = seq.int(n_train + n_validation + 1L, control$n_total)
  )
  structure(
    list(graph = graph, pairs = pairs, long_pairs = long_pairs,
         simulation = simulation, split = split, signal = signal,
         control = control),
    class = c("gls_simulation", "list")
  )
}

.validate_count_matrix <- function(Y) {
  Y <- as.matrix(Y)
  storage.mode(Y) <- "double"
  if (nrow(Y) < 3L || ncol(Y) < 2L || any(!is.finite(Y)) || any(Y < 0) ||
      any(abs(Y - round(Y)) > sqrt(.Machine$double.eps))) {
    stop("Y must be a finite nonnegative integer-valued matrix with at least 3 rows and 2 columns.",
         call. = FALSE)
  }
  Y
}

#' Fit a graph-shrinkage GLS model
#'
#' Counts are transformed with `log1p()` lag features centered and scaled from
#' the training rows only. Deterministic time and seasonal covariates are also
#' centered on the training period. The fitted object retains this preprocessing
#' so DSS and sequential prediction use the same frozen transformation.
#'
#' @param Y Time-by-series nonnegative integer count matrix.
#' @param graph A graph returned by [gls_grid()] or an equivalent list.
#' @param train_rows Rows of `Y` used to fit the posterior.
#' @param pre_history Optional matrix with at least one count row preceding `Y`.
#' @param pairs Optional candidate dictionary; defaults to [gls_pairs()].
#' @param time_covariate Optional known time covariate for all rows of `Y`.
#' @param season_covariate Optional known seasonal covariate for all rows of `Y`.
#' @param means Optional prior centering means, one per series.
#' @param W Optional physical network matrix used by the static network term.
#' @param lag_reference_scale Optional source-specific scale used by a known
#'   data-generating transformation. This is mainly for exact simulation
#'   reproduction; ordinary analyses should leave it `NULL`.
#' @param signal Numeric scenario label used only for deterministic seeds.
#' @param label Human-readable fit label.
#' @param control A [gls_control()] object.
#' @param draw_dir Optional directory for posterior draw storage. Each fit
#'   creates a separate run subdirectory. With `NULL`, draws remain in RAM.
#' @param chunk_size Maximum retained draws per chain per disk chunk.
#' @return A `gls_fit` object containing frozen inputs and posterior draws or
#'   a disk draw index. Use [gls_load_draws()] to access the full arrays.
#' @export
gls_fit <- function(
    Y, graph, train_rows = seq_len(nrow(Y)), pre_history = NULL, pairs = NULL,
    time_covariate = NULL, season_covariate = NULL, means = NULL, W = NULL,
    lag_reference_scale = NULL, signal = 0,
    label = "GLS dynamic nonlocal domain", control = gls_control(),
    draw_dir = NULL, chunk_size = 100L) {
  Y <- .validate_count_matrix(Y)
  graph <- .validate_gls_graph(graph)
  control <- .validate_gls_control(control)
  if (identical(control$baseline_pooling, "adaptive"))
    stop("Use gls_fit_general() for adaptive baseline pooling.", call. = FALSE)
  if (!is.null(control$nb_size_prior))
    stop("Use gls_fit_general() for a sampled negative binomial size.", call. = FALSE)
  if (control$discount_update == "collapsed")
    stop("Use gls_fit_general() for collapsed discount sampling.", call. = FALSE)
  if (control$factor_shift)
    stop("Use gls_fit_general() for factor_shift.", call. = FALSE)
  if (control$local_scale_transport)
    stop("Use gls_fit_general() for local_scale_transport.", call. = FALSE)
  if (control$global_scale_interweave || control$global_scale_transport)
    stop("Use gls_fit_general() for noncentered global-scale updates.", call. = FALSE)
  if (!is.null(control$fixed_tau))
    stop("Use gls_fit_general() for fixed_tau.", call. = FALSE)
  if (control$affinity_model != "fixed")
    stop("Use gls_fit_general() for learned Graph-Laplace affinity.", call. = FALSE)
  if (ncol(Y) != nrow(graph$edges)) {
    stop("The columns of Y must match graph$edges.", call. = FALSE)
  }
  train_rows <- sort(unique(as.integer(train_rows)))
  if (length(train_rows) < 3L || anyNA(train_rows) || min(train_rows) < 1L ||
      max(train_rows) > nrow(Y) || any(diff(train_rows) != 1L)) {
    stop("train_rows must select at least three consecutive valid rows of Y.",
         call. = FALSE)
  }
  if (is.null(pre_history)) {
    pre_history <- matrix(rep(Y[1L, ], times = 2L), nrow = 2L, byrow = TRUE)
  } else {
    pre_history <- as.matrix(pre_history)
    if (ncol(pre_history) != ncol(Y) || nrow(pre_history) < 1L ||
        any(!is.finite(pre_history)) || any(pre_history < 0)) {
      stop("pre_history must be a nonnegative matrix matching the columns of Y.",
           call. = FALSE)
    }
  }
  if (is.null(pairs)) pairs <- make_full_pairs(graph, control)
  if (is.data.frame(pairs) && !is.null(pairs[["lag"]]) && !isTRUE(all(pairs[["lag"]] == 1L)))
    stop("Use gls_fit_general() for multiple or delayed lags.", call. = FALSE)
  needed_pair_fields <- c("target", "source", "affinity")
  if (!is.data.frame(pairs) || !all(needed_pair_fields %in% names(pairs)) ||
      !nrow(pairs)) {
    stop("pairs must be a nonempty GLS candidate data frame.", call. = FALSE)
  }
  n <- nrow(Y)
  if (is.null(time_covariate)) time_covariate <- make_time_covariate(n)
  if (is.null(season_covariate)) {
    season_covariate <- make_season_covariate(n, control)
  }
  if (length(time_covariate) != n || length(season_covariate) != n ||
      any(!is.finite(time_covariate)) || any(!is.finite(season_covariate))) {
    stop("Time and seasonal covariates must be finite vectors matching nrow(Y).",
         call. = FALSE)
  }
  time_covariate <- time_covariate - mean(time_covariate[train_rows])
  season_covariate <- season_covariate - mean(season_covariate[train_rows])
  raw_lags <- make_lags(Y, pre_history, rep(0, ncol(Y)), rep(1, ncol(Y)), 1L)
  standardized <- standardize_lags_from_train(raw_lags, train_rows)
  X <- standardized$lags[, , 1L]
  if (is.null(W)) W <- graph$W
  W <- as.matrix(W)
  if (!identical(dim(W), c(ncol(Y), ncol(Y))) || any(!is.finite(W))) {
    stop("W must be a finite square matrix matching ncol(Y).", call. = FALSE)
  }
  if (!is.null(lag_reference_scale)) {
    if (length(lag_reference_scale) != ncol(Y) ||
        any(!is.finite(lag_reference_scale)) || any(lag_reference_scale <= 0)) {
      stop("lag_reference_scale must contain one positive value per series.",
           call. = FALSE)
    }
    W <- sweep(W, 2L, standardized$scale / lag_reference_scale, "*")
  }
  if (is.null(means)) means <- colMeans(Y[train_rows, , drop = FALSE])
  if (length(means) != ncol(Y) || any(!is.finite(means)) || any(means <= 0)) {
    stop("means must contain one positive finite value per series.", call. = FALSE)
  }
  draw_store <- .gls_prepare_draw_store(draw_dir, chunk_size)
  fit <- fit_gls(
    Y[train_rows, , drop = FALSE], X[train_rows, , drop = FALSE],
    time_covariate[train_rows], season_covariate[train_rows], W, pairs,
    means, signal, label, control, draw_store
  )
  fit$Y <- Y
  fit$X <- X
  fit$time_covariate <- time_covariate
  fit$season_covariate <- season_covariate
  fit$train_rows <- train_rows
  fit$pre_history <- pre_history
  fit$scaler <- list(center = standardized$center, scale = standardized$scale)
  fit$graph <- graph
  fit$control <- control
  fit$backend <- control$backend
  fit$signal <- signal
  class(fit) <- c("gls_fit", "list")
  fit
}

#' Diagnose a GLS posterior fit
#'
#' @param object A fitted [gls_fit()], [gls_fit_general()], [gls_fit_study()]
#'   or [gls_fit_adaptive()] object.
#' @param truth_pairs Optional data frame with `target` and `source` columns for
#'   marking injected pairs in simulation diagnostics.
#' @param model_id Identifier stored in the returned table.
#' @param control Optional replacement [gls_control()] object.
#' @return For adaptive GLS, posterior means, standard deviations, rank-normalized
#'   split Rhat and bulk and tail effective sample sizes. Diagnostics are NA
#'   for fewer than two chains, fewer than eight draws per chain, or a
#'   constant chain. Other fits return their original diagnostic tables.
#' @export
gls_diagnostics <- function(object, truth_pairs = NULL,
                             model_id = "GLS_continuous",
                             control = object$control) {
  if (inherits(object, "gls_adaptive_fit")) return(.agls_diagnostics(object))
  if (!inherits(object, c("gls_fit", "gls_general_fit", "gls_study_fit"))) {
    stop("object must be a gls_fit, gls_general_fit, or gls_study_fit.",
         call. = FALSE)
  }
  if (inherits(object, "gls_study_fit")) {
    control <- .gls_study_validate_control(control)
    out <- .gls_study_convergence(gls_load_draws(object), object$signal, control)
    out$Converged <- out$PassRhat & out$PassESS
    return(out)
  }
  if (inherits(object, "gls_general_fit")) {
    control <- .validate_gls_control(control)
    out <- basic_convergence(.gls_general_diagnostic_view(object), object$signal, control)
    out$Converged <- out$PassRhat & out$PassESS
    return(out)
  }
  control <- .validate_gls_control(control)
  if (is.null(truth_pairs)) {
    truth_pairs <- data.frame(target = integer(), source = integer())
  }
  if (!all(c("target", "source") %in% names(truth_pairs))) {
    stop("truth_pairs must contain target and source columns.", call. = FALSE)
  }
  diagnose_fit(gls_load_draws(object), object$signal, model_id, truth_pairs, control)
}

#' Select a sparse GLS network with joint DSS
#'
#' The posterior quadratic DSS path is built from the training period. A common
#' sparsity level is selected by the smallest support within one paired standard error of the best rolling validation loss.
#'
#' @param criterion Validation loss. The default averages the fitted Poisson
#'   or NB probabilities across draws before taking the negative logarithm.
#'   Poisson deviance scores the predictive mean for either likelihood.
#' @param object A [gls_fit()], [gls_fit_general()] or [gls_fit_study()] result.
#' @param validation_rows Rows held out from posterior fitting.
#' @param control Optional replacement [gls_control()] object.
#' @return A `gls_dss` object with the selected multipliers, support, and path.
#' @export
gls_dss <- function(object, validation_rows, control = object$control,
                    criterion = c("mean_neg_log_prob", "poisson_deviance")) {
  criterion <- match.arg(criterion)
  if (!inherits(object, c("gls_fit", "gls_general_fit", "gls_study_fit"))) {
    stop("object must be a gls_fit, gls_general_fit, or gls_study_fit.",
         call. = FALSE)
  }
  control <- if (inherits(object, "gls_study_fit")) {
    .gls_study_validate_control(control)
  } else {
    .validate_gls_control(control)
  }
  validation_rows <- sort(unique(as.integer(validation_rows)))
  if (!length(validation_rows) || anyNA(validation_rows) ||
      min(validation_rows) < 1L || max(validation_rows) > nrow(object$Y) ||
      any(validation_rows %in% object$train_rows)) {
    stop("validation_rows must be valid rows outside the training set.",
         call. = FALSE)
  }
  if (!inherits(object, "gls_general_fit")) object <- gls_load_draws(object)
  ans <- if (inherits(object, "gls_study_fit")) {
    .gls_study_run_dss(
      object, object$X[object$train_rows, , drop = FALSE],
      object$covariates[object$train_rows, , drop = FALSE],
      object$Y[object$train_rows, , drop = FALSE], object$X,
      object$covariates, object$Y, validation_rows, integer(),
      object$signal, control, criterion = criterion
    )
  } else if (inherits(object, "gls_general_fit")) {
    run_general_dss(
      object, object$X[object$train_rows, , drop = FALSE],
      object$covariates[object$train_rows, , drop = FALSE], object$X,
      object$covariates, object$Y, validation_rows, object$signal, control, criterion = criterion
    )
  } else {
    run_dss(
      object, object$X[object$train_rows, , drop = FALSE],
      object$time_covariate[object$train_rows],
      object$season_covariate[object$train_rows], object$X,
      object$time_covariate, object$season_covariate, object$Y,
      validation_rows, object$signal, control, criterion = criterion
    )
  }
  ans$criterion <- criterion
  ans$validation_rows <- validation_rows
  class(ans) <- c("gls_dss", "list")
  ans
}

#' Sequential one-step prediction from a GLS fit
#'
#' @param object A fitted [gls_fit()] object.
#' @param rows Rows to score and predict.
#' @param conditioning_rows Optional earlier held-out rows whose observed counts
#'   are assimilated before the requested prediction rows.
#' @param d Optional DSS multipliers, usually `gls_dss(fit, validation)$d`.
#' @param label Prediction label.
#' @param control Optional replacement [gls_control()] object.
#' @param ... Reserved for compatibility with the generic.
#' @return A `gls_prediction` containing intensity and count draws.
#' @export
predict.gls_fit <- function(object, rows, conditioning_rows = integer(),
                             d = NULL, label = object$label,
                             control = object$control, ...) {
  control <- .validate_gls_control(control)
  rows <- as.integer(rows)
  conditioning_rows <- as.integer(conditioning_rows)
  all_rows <- c(conditioning_rows, rows)
  if (!length(rows) || anyNA(all_rows) || any(all_rows < 1L) ||
      any(all_rows > nrow(object$Y)) || is.unsorted(all_rows, strictly = TRUE)) {
    stop("conditioning_rows followed by rows must be strictly increasing valid indices.",
         call. = FALSE)
  }
  if (!is.null(d) && (length(d) != nrow(object$pairs) || any(!is.finite(d)))) {
    stop("d must be NULL or one finite DSS multiplier per candidate pair.",
         call. = FALSE)
  }
  ans <- predict_gls(
    gls_load_draws(object), object$X, object$time_covariate, object$season_covariate,
    object$Y, rows, conditioning_rows, d, label, object$signal, control
  )
  ans$rows <- rows
  ans$conditioning_rows <- conditioning_rows
  class(ans) <- c("gls_prediction", "list")
  ans
}

#' Score GLS posterior predictions
#'
#' @param prediction A GLS prediction from `predict()`. For adaptive GLS
#'   the point scores use the mean integrated over the next innovations.
#' @param Y Observed count matrix.
#' @param truth Optional true intensity matrix. When unavailable, use `Y` to
#'   omit a distinct DGP-intensity target from interpretation.
#' @param signal Numeric scenario label.
#' @param control A [gls_control()] object.
#' @return One-row data frame of predictive metrics.
#' @export
gls_score <- function(prediction, Y, truth = Y, signal = 0,
                       control = gls_control()) {
  if (!inherits(prediction, "gls_prediction")) {
    stop("prediction must be a gls_prediction.", call. = FALSE)
  }
  Y <- as.matrix(Y)
  truth <- as.matrix(truth)
  if (!identical(dim(Y), dim(truth))) stop("Y and truth must have the same dimensions.", call. = FALSE)
  prediction_metrics(prediction, Y, truth, prediction$rows, signal,
                     .validate_gls_control(control))
}

#' Run the packaged sparse multi-hop example
#'
#' This convenience function performs simulation, posterior fitting, diagnostics,
#' amplitude screening and continuous prediction (optionally DSS) with the same frozen preprocessing.
#' Smoke and quick profiles are computational checks, not scientific evidence.
#'
#' @param profile Control profile passed to [gls_control()].
#' @param signal Injected two-hop RMS amplitude.
#' @param side Square-grid side length.
#' @param control Optional explicit control object. When supplied, `profile` is
#'   ignored.
#' @inheritParams gls_fit
#' @return A `gls_example` bundle containing simulation, fit, diagnostics, screen, optional DSS,
#'   predictions, and score tables.
#' @export
#' @examples
#' if (interactive()) {
#'   result <- gls_run_multihop_example("smoke")
#'   result$scores
#' }
gls_run_multihop_example <- function(profile = c("smoke", "quick", "default"),
                                      signal = 0.20, side = 3L,
                                      control = NULL, draw_dir = NULL,
                                      chunk_size = 100L) {
  profile <- match.arg(profile)
  if (is.null(control)) control <- gls_control(profile)
  design <- gls_simulate_multihop(signal, side, control)
  sim <- design$simulation
  fit <- gls_fit(
    sim$Y, design$graph, train_rows = design$split$train,
    pre_history = sim$pre_history, pairs = design$pairs,
    time_covariate = sim$time_covariate,
    season_covariate = sim$season_covariate, means = sim$means,
    lag_reference_scale = sim$scale, signal = signal, control = control,
    draw_dir = draw_dir, chunk_size = chunk_size
  )
  posterior <- gls_load_draws(fit)
  diagnostics <- gls_diagnostics(posterior, design$long_pairs, control = control)
  dss <- if (control$selection == "dss") gls_dss(posterior, design$split$validation, control)
  continuous <- predict(
    posterior, design$split$test, design$split$validation,
    label = "GLS", control = control
  )
  sparse <- if (!is.null(dss)) predict(
    posterior, design$split$test, design$split$validation, d = dss$d,
    label = "GLSS", control = control
  )
  scores <- rbind(
    gls_score(continuous, sim$Y, sim$lambda, signal, control),
    if (!is.null(dss)) gls_score(sparse, sim$Y, sim$lambda, signal, control)
  )
  structure(
    list(design = design, fit = fit, diagnostics = diagnostics,
         screen = gls_screen(posterior), dss = dss,
         predictions = list(continuous = continuous, dss = sparse),
         scores = scores),
    class = c("gls_example", "list")
  )
}

#' @export
print.gls_fit <- function(x, ...) {
  cat("Bayesian dynamic count network fit\n")
  cat("  series:", ncol(x$Y), "\n")
  cat("  training times:", length(x$train_rows), "\n")
  cat("  candidate pairs:", nrow(x$pairs), "\n")
  cat("  posterior draws:", .gls_retained_draw_count(x), "across", length(x$chains), "chains\n")
  cat("  elapsed seconds:", format(x$elapsed, digits = 4L), "\n")
  invisible(x)
}

#' @export
summary.gls_fit <- function(object, ...) {
  object <- gls_load_draws(object)
  diagnostics <- gls_diagnostics(object)
  structure(list(
    label = object$label,
    series = ncol(object$Y),
    training_times = length(object$train_rows),
    candidate_pairs = nrow(object$pairs),
    posterior_draws = nrow(object$alpha),
    elapsed = object$elapsed,
    screen = gls_screen(object),
    # Compatibility with callers of the original summary API.
    posterior_inclusion_probability = colMeans(object$amplitude > object$control$delta_A),
    convergence = convergence_summary(diagnostics, object$control),
    diagnostics = diagnostics
  ), class = c("summary.gls_fit", "list"))
}

#' @export
print.summary.gls_fit <- function(x, ...) {
  cat("GLS posterior summary\n")
  cat("  series:", x$series, "\n")
  cat("  training times:", x$training_times, "\n")
  cat("  candidate pairs:", x$candidate_pairs, "\n")
  cat("  posterior draws:", x$posterior_draws, "\n")
  cat("  all monitored parameters converged:",
      x$convergence$AllConverged[1L], "\n")
  invisible(x)
}

#' @export
print.gls_dss <- function(x, ...) {
  cat("GLSS joint DSS selection\n")
  cat("  selected pairs:", sum(x$selected), "/", length(x$selected), "\n")
  cat("  validation loss:", format(x$validation_loss, digits = 5L), "\n")
  cat("  relative degradation:",
      format(x$relative_validation_degradation, digits = 5L), "\n")
  invisible(x)
}
