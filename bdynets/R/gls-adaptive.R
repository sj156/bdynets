#' Configure adaptive GLS
#'
#' @param n_iter,burn_mcmc Total sweeps per chain and initial sweeps discarded.
#' @param thin Save every thin-th sweep after warm-up.
#' @param n_chains Number of independently seeded chains.
#' @param seed Nonnegative base seed.
#' @param center_sweeps Number of initial warm-up sweeps that remove
#'   receiver averages from the loading rows before updating them. Set zero
#'   for unrestricted initialization. This applies only to a complete
#'   single-lag design and cannot extend beyond warm-up.
#' @param interweave Include the joint level and factor, common lag shift
#'   and noncentered level transitions. The common lag shift requires
#'   a complete single-lag design. Controls for expanded moves are separate.
#' @param lag_lower,level_lower Lower grid endpoints, 0.90 for the lag factor
#'   and 0.80 for the common level by default.
#'   The grids end at 0.99 in steps of 0.01. For a sensitivity fit set
#'   either endpoint to 0.40. Explicit grids take precedence.
#' @param discount_grid Distinct lag discounts in (0,1), in the order used
#'   for discount_prior. With the level disabled, the default is the old
#'   grid (0.90, 0.95, 0.98, 0.995) unless lag_lower is specified.
#' @param discount_prior,level_prior Positive base weights in grid order,
#'   normalised automatically. The generated grids give independent masses
#'   proportional to `d^18`, the Beta(19,1) density at d. The default
#'   discrete means are 0.9598 for the lag factor and 0.9478 for the
#'   common level. Both modes are 0.99. Other supports have
#'   uniform weights unless supplied explicitly. A lag-dependent design
#'   penalty can change the marginal prior.
#' @param level_discount Distinct discounts in (0,1] for a common log level
#'   in matched Poisson or NB fits. Requires `projected_scale` and
#'   independent network effects (`re_ar = 0`). Both matched models
#'   learn this discount by default. NULL omits the level. A scalar fixes
#'   the discount. One gives a single static log shift.
#' @param level_scale Positive innovation reference SD, default 0.35.
#'   Increments have variance `level_scale^2 * (1 - delta) / delta`.
#' @param level_initial_sd Positive prior SD at the first training row,
#'   default 0.10. The first level has mean zero.
#' @param common_loading_penalty Nonnegative weight on the extra quartic
#'   penalty for the lag loading in the common direction. For each row
#'   project the vector H onto the unit vector of ones, divide by the
#'   effective projected scale and add half this weight times the fourth
#'   power to the negative log prior. Defaults to 1 with the level, zero
#'   without. A zero weight retains the receiver-specific penalty only.
#' @param dynamic_shrinkage If TRUE, assign the global loading SD ratio a
#'   uniform base prior from zero to dynamic_loading_scale before applying
#'   the joint design tilt. Requires innovation_reference. The default FALSE
#'   preserves the fixed-scale model.
#' @param dynamic_loading_scale Positive prior SD ratio of the loading
#'   to the static coefficient within a pair.
#' @param graph_weighting Learn a cross-lag graph gradient. Setting FALSE
#'   retains the graph random effects and both lag scales.
#' @param likelihood Observation distribution, Poisson, negative binomial or
#'   "split" for a negative binomial total with multinomial allocation.
#'   Split fits require a total design in [gls_fit_adaptive()].
#' @param nb_size_prior For NB, "kowal", "epinow2", or a named vector
#'   with positive median and log_sd as in [gls_control()].
#' @param expanded Use training-only starts, a joint calendar and lag update,
#'   common calendar shifts and noncentered scale updates where applicable.
#'   NULL enables these for calendar, history, multi-lag and sparse models.
#'   FALSE disables the additional moves and uses a direct history update.
#' @param graph_ar,level_ar Optional fixed AR(1) coefficients for the graph
#'   field and common level, respectively. NULL estimates each coefficient
#'   on (-0.98, 0.98). A zero coefficient retains contemporaneous innovations
#'   while removing temporal persistence of that component. Fixed values
#'   are stored in each draw and excluded from convergence diagnostics.
#'   In split models level_ar is always zero. The common shift used during
#'   augmentation has no effect on probabilities or the total forecast.
#' @param work_prior Optional workstation sampler for expanded matched Poisson or NB
#'   fits. Use "adaptive" for the beta-prime variance rule, "graph" for that
#'   rule with the common variance share fixed to zero, or "light" for the
#'   half-normal on the square root of relative extra variance. Enables
#'   finite nonnegative imputed covariates in aligned lag matrices only.
#'   Observed outcomes must remain integer counts.
#' @param innovation_reference Optional reference discount in (0,1) used with
#'   projected_scale. The joint penalty applies to the dynamic loading times
#'   the innovation standard deviation, relative to that at the reference
#'   discount. Grid weights apply before this joint prior adjustment.
#' @param projected_scale Positive log-rate scale for matched Poisson or NB
#'   dynamics. With this option the factor innovations have variance
#'   \eqn{(1-\delta)/\delta} for discount \eqn{\delta}, independent of counts.
#'   The joint training-design prior is multiplied by
#'   \eqn{\exp[-\frac{1}{2}\sum_{ti}(H_{ti}/s)^4]}, where \eqn{H} is the
#'   lag loading matrix and \eqn{s} is this scale. For example, use
#'   `log(2)/qnorm(.975)`. This soft penalty provides no guarantee on new
#'   covariates or on posterior moments. RE-GLS also refreshes the grid
#'   index and Gaussian allocation jointly. With the common level the default
#'   is `log(2)/qnorm(.975)`. Without it, NULL retains the earlier
#'   observation-dependent discount reference.
#' @param matched Select `"GLS"` or `"RE-GLS"` for a matched comparison with
#'   identical regression priors. The default is `"RE-GLS"` for Poisson
#'   and NB. Use `matched = NULL` for the original adaptive AR model.
#'   Split counts or supplied graph_ar or level_ar values select the
#'   original family when matched is omitted. See [gls_fit_adaptive()].
#' @param common_shrinkage If TRUE, shrink the common variance share in
#'   matched RE-GLS using the graph precision. The common fraction of the
#'   variance of the precision-weighted network average has a Beta(1/2, 3)
#'   prior. This leaves the marginal scale prior unchanged. The default
#'   FALSE retains the original model. Incompatible with work_prior = "graph".
#' @param re_ar For matched RE-GLS, `"learn"` estimates a single signed
#'   stationary AR coefficient for the entire network effect. A scalar
#'   strictly between -1 and 1 fixes it. The default zero uses the original
#'   independent model and the same random streams.
#' @param re_phi_sd Prior SD for `atanh(phi)` under `re_ar = "learn"`.
#'   Its zero-centered normal prior puts 95 percent of its mass between
#'   -0.5 and 0.5 on the correlation scale by default.
#' @param progress_every Report progress at this interval, or zero for silence.
#' @return Validated options for [gls_fit_adaptive()]. The iteration defaults
#'   do not guarantee convergence. Inspect [gls_diagnostics()] across chains.
#' @export
gls_adaptive_control <- function(n_iter = 2000L, burn_mcmc = n_iter %/% 2L,
                                 thin = 1L, n_chains = 4L, seed = 2026L,
                                 center_sweeps = min(30L, burn_mcmc %/% 2L),
                                 interweave = TRUE,
                                 discount_grid = if (!is.null(level_discount) || !missing(lag_lower))
                                   .agls_support(lag_lower) else c(.90, .95, .98, .995),
                                 dynamic_loading_scale = .25, graph_weighting = TRUE,
                                 likelihood = c("poisson", "nb", "split"),
                                 nb_size_prior = if (likelihood == "nb") "kowal" else NULL,
                                 progress_every = 0L, expanded = NULL,
                                 graph_ar = NULL, level_ar = NULL,
                                 matched = if (likelihood[1L] == "split" ||
                                   !is.null(graph_ar) || !is.null(level_ar)) NULL else "RE-GLS",
                                 work_prior = NULL,
                                 projected_scale = if (!is.null(level_discount))
                                   log(2)/stats::qnorm(.975) else NULL,
                                 innovation_reference = NULL,
                                 dynamic_shrinkage = FALSE, re_ar = 0,
                                 re_phi_sd = atanh(.5)/stats::qnorm(.975),
                                 common_shrinkage = FALSE,
                                 level_discount = if (!is.null(matched) && isTRUE(re_ar == 0))
                                   .agls_support(level_lower) else NULL,
                                 level_scale = .35, discount_prior = NULL,
                                 level_prior = NULL, lag_lower = .90, level_lower = .80,
                                 level_initial_sd = .10,
                                 common_loading_penalty = if (is.null(level_discount)) 0 else 1) {
  if (!is.logical(common_shrinkage) || length(common_shrinkage)!=1L ||
      !is.null(dim(common_shrinkage)) || is.na(common_shrinkage))
    stop("common_shrinkage must be TRUE or FALSE.")
  if (common_shrinkage && !identical(matched,"RE-GLS"))
    stop("common_shrinkage requires matched RE-GLS.")
  if (common_shrinkage && isTRUE(work_prior == "graph"))
    stop("common_shrinkage is unavailable when work_prior = 'graph' fixes omega to zero.")
  if (!identical(re_ar,"learn") &&
      !(is.numeric(re_ar) && is.null(dim(re_ar)) && length(re_ar)==1L &&
        is.finite(re_ar) && abs(re_ar)<1))
    stop('re_ar must be "learn" or one fixed correlation strictly between -1 and 1.')
  if (!is.numeric(re_phi_sd) || length(re_phi_sd)!=1L || !is.null(dim(re_phi_sd)) ||
      !is.finite(re_phi_sd) || re_phi_sd<=0)
    stop("re_phi_sd must be positive and finite.")
  use_ar <- identical(re_ar,"learn") || re_ar != 0
  if (use_ar && !identical(matched,"RE-GLS"))
    stop("Nonzero or learned re_ar requires matched RE-GLS.")
  if (!is.logical(dynamic_shrinkage) || length(dynamic_shrinkage)!=1L ||
      is.na(dynamic_shrinkage) || (dynamic_shrinkage && is.null(innovation_reference)))
    stop("dynamic_shrinkage must be logical and requires innovation_reference when enabled.")
  if (!is.null(work_prior) &&
     (length(work_prior)!=1L || !work_prior %in% c("adaptive","graph","light") ||
      is.null(matched) || !likelihood[1] %in% c("poisson","nb") || !isTRUE(expanded)))
    stop("Workstation settings require an expanded matched Poisson or NB model.")
  likelihood <- match.arg(likelihood)
  if (!is.null(matched) && likelihood == "split")
    stop("Matched models require Poisson or NB.")
  if (!is.null(projected_scale) &&
      (is.null(matched) || !likelihood %in% c("poisson","nb") || !is.numeric(projected_scale) ||
       length(projected_scale)!=1L || !is.null(dim(projected_scale)) ||
       !is.finite(projected_scale) || projected_scale<=0 ||
       !is.finite(projected_scale^4) || projected_scale^4==0))
    stop("projected_scale requires a positive finite scale and matched Poisson or NB GLS or RE-GLS.")
  if (!is.numeric(level_scale) || length(level_scale)!=1L || !is.null(dim(level_scale)) ||
      !is.finite(level_scale) || level_scale<=0 || !is.finite(level_scale^2) || level_scale^2==0)
    stop("level_scale must be a positive finite scalar with representable variance.")
  if (!is.numeric(level_initial_sd) || length(level_initial_sd)!=1L || !is.null(dim(level_initial_sd)) ||
      !is.finite(level_initial_sd) || level_initial_sd<=0 || !is.finite(level_initial_sd^2) || level_initial_sd^2==0)
    stop("level_initial_sd must be positive with representable variance.")
  if (!is.numeric(common_loading_penalty) || length(common_loading_penalty)!=1L ||
      !is.null(dim(common_loading_penalty)) || !is.finite(common_loading_penalty) ||
      common_loading_penalty<0)
    stop("common_loading_penalty must be nonnegative and finite.")
  if (!is.null(level_discount)) {
    if (is.null(projected_scale) || use_ar)
      stop("level_discount requires projected_scale and re_ar = 0 in a matched fit.")
    u <- level_discount
    if (!is.numeric(u) || !length(u) || !is.null(dim(u)) || anyDuplicated(u) ||
        any(!is.finite(u) | u<=0 | u>1))
      stop("level_discount must contain distinct discounts in (0, 1].")
    v <- level_scale^2 * ((1-u)/u)
    if (any(!is.finite(v) | (u<1 & v==0)))
      stop("Unrepresentable innovation variance for level_discount and level_scale.")
  }
  if (!is.null(innovation_reference)) {
    z <- innovation_reference
    if (is.null(projected_scale) || !is.numeric(z) || !is.null(dim(z)) ||
        length(z)!=1L || !is.finite(z) || z<=0 || z>=1)
      stop("innovation_reference must be a discount in (0,1) with projected_scale.")
  }
  if (!is.null(matched)) {
    zero <- function(x) is.null(x) ||
      (is.numeric(x) && is.null(dim(x)) && length(x) == 1L && isTRUE(x == 0))
    if (!is.character(matched) || length(matched) != 1L || !matched %in% c("GLS", "RE-GLS") ||
        likelihood == "split" || !zero(level_ar) || !zero(graph_ar))
      stop("Matched models require GLS or RE-GLS with Poisson or NB. Use re_ar for persistence and leave graph_ar and level_ar at zero or NULL.")
    level_ar <- graph_ar <- 0
    interweave <- FALSE
    center_sweeps <- 0L
  }
  cfg <- list(n_iter = n_iter, burn_mcmc = burn_mcmc, thin = thin, n_chains = n_chains,
              seed = seed, center_sweeps = center_sweeps, progress_every = progress_every)
  for (key in names(cfg)) {
    cfg[[key]] <- .agls_integer(cfg[[key]], key, as.integer(key %in% c("n_iter", "thin", "n_chains")))
  }
  if (cfg$n_iter - cfg$burn_mcmc < thin || center_sweeps > burn_mcmc)
    stop("Require center_sweeps <= burn_mcmc and at least one saved draw per chain.")
  if (as.double(seed) + n_chains + 14 > .Machine$integer.max)
    stop("Seed too large for independent chains.")
  if (!is.numeric(discount_grid) || !is.null(dim(discount_grid)) || !length(discount_grid) || anyDuplicated(discount_grid) ||
      any(!is.finite(discount_grid) | discount_grid <= 0 | discount_grid >= 1))
    stop("discount_grid must contain distinct discounts in (0, 1).")
  if (!is.numeric(dynamic_loading_scale) || length(dynamic_loading_scale) != 1L ||
      !is.finite(dynamic_loading_scale) || dynamic_loading_scale <= 0)
    stop("dynamic_loading_scale must be positive.")
  if (!is.logical(graph_weighting) || length(graph_weighting) != 1L || is.na(graph_weighting))
    stop("graph_weighting must be TRUE or FALSE.")
  if (!is.logical(interweave) || length(interweave) != 1L || is.na(interweave))
    stop("interweave must be TRUE or FALSE.")
  if (!is.null(expanded) && (!is.logical(expanded) || length(expanded) != 1L || is.na(expanded)))
    stop("expanded must be NULL, TRUE or FALSE.")
  for (ar in list(graph_ar, level_ar)) {
    if (!is.null(ar) && (!is.numeric(ar) || length(ar) != 1L || !is.null(dim(ar)) ||
                         !is.finite(ar) || abs(ar) >= .98))
      stop("graph_ar and level_ar must be NULL or scalars strictly inside (-0.98, 0.98).")
  }
  if (likelihood == "split") {
    if (!is.null(level_ar) && level_ar != 0)
      stop("The split model uses the total design instead of a common AR level.")
    level_ar <- 0
  }
  .gls_validate_size_prior(nb_size_prior)
  if ((likelihood == "nb") == is.null(nb_size_prior))
    stop("likelihood conflicts with nb_size_prior.")
  if (!is.null(projected_scale)) {
    if (any(!is.finite((1-discount_grid)/discount_grid)))
      stop("Projected innovation variance must be finite.")
    cfg$projected_scale <- as.numeric(projected_scale)
    if (!is.null(innovation_reference)) {
      if (dynamic_shrinkage) cfg$dynamic_shrinkage <- TRUE
      cfg$innovation_reference <- as.numeric(innovation_reference)
      for(delta in discount_grid) .agls_dynamics(delta,projected_scale,innovation_reference)
    }
  }
  if (common_loading_penalty > 0 && is.null(projected_scale))
    stop("common_loading_penalty requires projected_scale.")
  if (common_loading_penalty > 0 || !is.null(level_discount))
    cfg$common_loading_penalty <- as.numeric(common_loading_penalty)
  if (is.null(level_discount) && !is.null(level_prior))
    stop("level_prior requires level_discount.")
  if (!is.null(level_discount) || !is.null(discount_prior) || !missing(lag_lower))
    cfg$discount_prior <- .agls_grid_prior(discount_grid, discount_prior, "discount_prior")
  if (!is.null(level_discount))
    cfg$level_prior <- .agls_grid_prior(level_discount, level_prior, "level_prior")
  # Retain explicit opt-outs when a validated list is passed back to do.call().
  c(cfg, list(level_discount = if (!is.null(level_discount)) as.numeric(level_discount)),
      if (!is.null(level_discount)) list(level_scale=as.numeric(level_scale),
                                         level_initial_sd=as.numeric(level_initial_sd)),
      if (common_shrinkage) list(common_shrinkage=TRUE),
      if (use_ar) list(re_ar=unname(re_ar), re_phi_sd=as.numeric(re_phi_sd)),
      if (!is.null(work_prior)) list(work_prior=work_prior), list(matched = matched),
      if (!is.null(graph_ar)) list(graph_ar = as.numeric(graph_ar)),
      if (!is.null(level_ar)) list(level_ar = as.numeric(level_ar)),
      list(expanded = expanded, interweave = interweave, discount_grid = as.numeric(discount_grid),
              dynamic_loading_scale = unname(dynamic_loading_scale),
              graph_weighting = graph_weighting, likelihood = likelihood,
              nb_size_prior = nb_size_prior))
}

.agls_support <- function(lower) {
  if (!is.numeric(lower) || length(lower)!=1L || !is.null(dim(lower)) ||
      !is.finite(lower) || lower<.01 || lower>.99 || abs(100*lower-round(100*lower))>1e-10)
    stop("The lower endpoint must be a multiple of 0.01 between 0.01 and 0.99.")
  seq.int(round(100*lower),99L)/100
}

.agls_grid_prior <- function(grid, weights, name) {
  if (is.null(weights)) {
    # Also recognise seq(lower,.99,by=.01) and reordered supports.
    if (length(grid)<=99L &&
        max(abs(sort(grid)-seq.int(100L-length(grid),99L)/100)) < 1e-12) {
      mass <- as.numeric(grid)^18
      return(mass/sum(mass))
    }
    return(rep(1/length(grid), length(grid)))
  }
  if (!is.numeric(weights) || !is.null(dim(weights)) || length(weights)!=length(grid) ||
      any(!is.finite(weights) | weights <= 0) || !is.finite(sum(weights)))
    stop(name, " must have one finite positive weight per grid point and a finite sum.")
  w <- as.numeric(weights)
  if (abs(sum(w)-1) > 4*.Machine$double.eps) w <- w/sum(w)
  if (any(w==0)) stop(name, " contains unrepresentable normalised mass.")
  w
}

.agls_integer <- function(x, key, lower = 0L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < lower ||
      x > .Machine$integer.max || x != floor(x))
    stop(key, " must be an integer >= ", lower, ".", call. = FALSE)
  as.integer(x)
}

# The correlation is shared by the Gaussian field and the scale copula.
# Scores for ordered lag pairs may be asymmetric even though K is symmetric.
.agls_graph <- function(graph, series, scores, weighting, pairs = NULL) {
  graph <- .validate_gls_graph(graph)
  A <- graph$A
  k <- length(series)
  if (nrow(A) != k || any(A < 0) || any(diag(A) != 0))
    stop("Graph must have one node per series, nonnegative weights and zero diagonal.")
  if (!is.null(graph$edges$name) && !identical(as.character(graph$edges$name), series))
    stop("Graph node names must match series order.")
  check_names <- function(x) {
    if (any(vapply(dimnames(x), function(nm) !is.null(nm) && !identical(nm, series), logical(1))))
      stop("Graph matrix names must match series order.")
  }
  check_names(A)
  S <- 1 * ((A + t(A)) > 0)
  R <- diag(1 + rowSums(S)) - .9 * S
  V <- solve(R)
  K <- cov2cor(V)
  precision <- R * outer(sqrt(diag(V)), sqrt(diag(V)))
  if (is.null(scores)) scores <- K
  if (!is.numeric(scores) || !identical(dim(scores), c(k, k)) || any(!is.finite(scores)))
    stop("graph_scores must be a finite target-by-source matrix matching the graph.")
  check_names(scores)
  if (is.null(pairs)) pairs <- .agls_dictionary(k, 1L, NULL)
  cross <- pairs$target != pairs$source
  feature <- numeric(nrow(pairs))
  x <- scores[cbind(pairs$target, pairs$source)][cross]
  if (weighting && length(x) && diff(range(x)) > 1e-10)
    feature[cross] <- (x - mean(x)) / sqrt(mean((x - mean(x))^2))
  delta <- if (length(x)) unname(diff(quantile(feature[cross], c(.1, .9)))) else 0
  contrast <- "uniform"
  if (any(feature != 0)) {
    contrast <- "90/10"
    if (delta <= 1e-9) {
      delta <- diff(range(feature[cross]))
      contrast <- "high/low"
    }
  }
  # The sampler fixes chi at zero for a constant feature. A dummy rate of
  # one then contributes zero to every prior log ratio.
  rate <- if (delta > 0) delta * log(20) / log(5) else 1
  pairs$graph_feature <- feature
  list(K = K, precision = precision, pairs = pairs, feature = feature, own = !cross,
       contrast = contrast, delta = delta, rate = rate)
}

#' Fit adaptive GLS to a network of count time series
#'
#' The default RE-GLS model learns separate discounts for the common log
#' level and the dynamic lag factor. Its contemporaneous network effects
#' are independent across rows. Use `matched = NULL` in the control for
#' the original common and graph AR model. Each admitted source, target and lag has
#' a static coefficient B and a loading L, with slope `B + L * beta[t]`.
#' The Poisson sampler uses the count likelihood directly. The optional NB
#' extension draws a common size and fresh gamma exposures each sweep.
#'
#' @details With `matched = "GLS"` the log mean consists of the baseline
#'   including the common level if enabled, and dynamic lags. With `matched = "RE-GLS"` the same predictor receives
#'   a stationary mean-zero Gaussian effect with marginal covariance
#'   `sigma^2 * (omega + (1 - omega) * K)`, where K is the graph correlation.
#'   Effects are independent over time by default. With `re_ar` enabled,
#'   a gap of g steps multiplies the previous effect by `phi^g` and scales
#'   the innovation covariance by `1 - phi^(2*g)`. The stationary initial
#'   distribution is used at the first training row. The correction
#'   `-sigma^2 / 2` preserves the mean marginally over the stationary effect.
#'   Conditional forecasts can respond to an inferred previous effect.
#'   With `level_discount`, a shared Gaussian log level enters every
#'   linear predictor with unit loading. Its independent innovations are
#'   separate from the lag factor and the centered-in-mean network multiplier.
#'   The level and pooled intercept share an additive direction. Proper
#'   priors regularize that direction and the sampler updates it jointly.
#'   Interpret the combined baseline and changes in the level. A static
#'   level is fixed within each posterior draw during rolling prediction.
#'   With the default work_prior = NULL, sigma has a half-normal prior with
#'   scale log(2) / qnorm(.975). Independently, omega is uniform on (0, 1).
#'   For expanded matched Poisson or NB fits with calendar covariates and positive
#'   training volume, work_prior = "adaptive" instead sets D = M expm1(sigma^2)
#'   and gives D/(1+D) a Beta(1/2, 3) distribution. M is the mean training
#'   total. The "graph" option also fixes omega at zero. The "light" option
#'   gives sqrt(D) a half-normal distribution with scale 1/qnorm(.975).
#'   With common_shrinkage = TRUE, the prior on omega is instead induced by
#'   q = s omega / (1 - omega + s omega) distributed as Beta(1/2, 3), where
#'   s is the sum of the entries of the inverse graph correlation matrix.
#'   This is the common share of the variance of the precision-weighted
#'   network average of the latent log effects. It is independent of sigma.
#'   These options leave the shared regression priors unchanged.
#'   Matched fits support Poisson and negative binomial counts. Both use
#'   the same reference filter based on the shared regression alone.
#'
#'   Own and cross lags have independent unit half-Cauchy global
#'   scales and a shared local half-Cauchy scale for each admitted term's B and L.
#'   The cross-lag SD also contains exp(chi * g), where g is centered and
#'   scaled to unit RMS over admitted cross-lag terms. For the 90th to 10th percentile
#'   difference D (range if tied), chi has exponential rate D log(20)/log(5).
#'   Thus the probability that the graph SD multiplier ratio exceeds five
#'   is 0.05, before local variation. Flat scores fix chi at zero. By default
#'   scores are correlations from the inverse of diag(1 + degree) - 0.9 S,
#'   where S is the binary symmetrized adjacency. These correlations still
#'   govern the graph field when lag weighting is disabled.
#'
#'   The earlier pooled working model remains available through
#'   [gls_fit_general()] with the historical baseline_pooling = "adaptive"
#'   option in [gls_control()]. Its fitted objects retain their original meaning.
#'
#' @param Y Time-by-series nonnegative count matrix in graph order.
#' @param graph Graph built by [gls_graph()] or [gls_grid()].
#' @param covariates Optional known calendar matrix with one row per time,
#'   without an intercept. Supply on the desired scale. Coefficients are
#'   pooled across receivers, separately for each column.
#' @param train_rows Contiguous training indices, at least three rows.
#'   By default, reserve the largest lag in rows for history unless
#'   pre_history or lag_counts provides the initial predictors.
#' @param pre_history Optional preceding counts in series order. Needed for early
#'   training rows unless lag_counts is supplied.
#' @param lags Positive, increasing temporal lags. With no dictionary use
#'   all ordered pairs at each lag, defaulting to lag one.
#' @param pairs Optional data frame with one-based target and source indices
#'   and a lag column (default one). Each receiver needs at least one term.
#'   Rows are sorted by target, lag, source. Excluded terms are absent.
#' @param lag_counts Optional list of raw lagged count matrices aligned with Y,
#'   named by lag. For omitted calendar rows, compute these on the original
#'   timeline using only observations available at each forecast origin.
#' @param history Optional numeric matrix aligned with Y, with a single
#'   shared standard normal slope. Supply a causally available history on
#'   its intended scale, estimating any centering on the training data.
#' @param total For likelihood "split", a list with slot (one stratum per
#'   row), x (matrix of known predictors without intercept), penalty (positive
#'   ridge weights in column order), size (positive NB size) and optionally
#'   decay (weight multiplier per stratum arrival, default 1) and huber
#'   (positive cutoff in units of the training mean to fit by penalized
#'   Huber loss instead of negative binomial likelihood). All strata
#'   need at least three training rows. Centering and response scaling use
#'   training rows within strata. See the split-model details below.
#' @details In a split fit the total follows a negative binomial law with
#'   mean given by a stratum-specific softplus regression. Coefficients use
#'   penalized likelihood or Huber estimation with online refits, without
#'   posterior uncertainty for those coefficients. Conditional on the total,
#'   the counts follow a multinomial distribution with probabilities given
#'   by the softmax of the adaptive GLS predictors. Graph fields and dynamic
#'   lag terms act on route log odds. A row-common auxiliary shift cancels
#'   exactly in the probabilities. A discounted multinomial Laplace reference
#'   determines the lag factor innovation variance using past observations.
#'
#'   With a common level, fitting warns once if at least 50 percent of
#'   retained draws pooled across chains for either discount lie within
#'   0.02 of its lower endpoint. Fixed grids and grids entirely in this
#'   band are excluded. See [gls_discount_summary()] for the two margins.
#' @param graph_scores Optional finite target-by-source matrix. Higher scores
#'   favor weaker cross-lag shrinkage. The diagonal is ignored.
#' @param control List of options from [gls_adaptive_control()].
#' @param re_steps Optional vector of positive integer elapsed times, one
#'   per row of Y. Entry t is the number of base intervals since the previous
#'   row. The first training entry is ignored. An
#'   all-even set of observed gaps does not identify the sign of phi. Defaults to unit steps. Only
#'   the RE-GLS effect uses this clock. The design and lag factor are unchanged.
#' @param mode_groups Optional list of two frozen pilot groups for an experimental
#'   bidirectional proposal in expanded matched Poisson GLS with calendar
#'   and history. Each group supplies the b, ell, calendar and pars matrices
#'   from training draws in the same order and design. Use independent
#'   pilot chains. Never estimate these groups from the chain being sampled.
#'   The default NULL leaves the usual updates unchanged.
#' @param max_workers Maximum concurrent chain workers. By default, use up
#'   to one per chain (four chains by default), respecting detected physical
#'   cores, scheduler limits and the mc.cores option. Set 1 for serial
#'   execution or when running independent fits in parallel. Unix uses
#'   forked processes, Windows uses local socket workers. Workers request
#'   one BLAS/OpenMP thread. On Unix install RhpcBLASctl or set BLAS thread
#'   limits to one before starting R if using a multithreaded BLAS.
#' @param checkpoint_dir Optional empty directory for resumable chains and
#'   disk-backed draws. Keep it with the fit or use [gls_load_draws()].
#' @param checkpoint_every Sweeps per checkpoint.
#' @param resume Resume a matching checkpoint, including the RNG state.
#' @return A gls_adaptive_fit with graph calibration, preprocessing and
#'   chains. After loading, each chain stores draws in rows. Each receiver
#'   block in b contains its intercept then its static slopes in dictionary
#'   order. If history is supplied, pars includes history_slope. Matrix
#'   ell stores loadings in pair order, beta includes time zero, pars holds
#'   scalar summaries and terminal states, and amplitude records slope RMS
#'   over the training rows. Use [gls_screen()] for directed links and
#'   [predict.gls_adaptive_fit()] for rolling forecasts. Matched fits
#'   store `sigma` and `omega` in `pars`, both set to zero for GLS.
#'   For persistent RE-GLS, `pars` also stores `re_phi`. The `last`
#'   matrix contains the terminal uncorrected log effect by receiver, paired
#'   with each draw. Independent matched fits omit it. All matched fits
#'   omit `amps`. With a common level, `level` has one column per training
#'   row. The `pars` matrix includes `level_last`, `level_discount`,
#'   `level_acc` (count-block acceptance), and `baseline_last` (pooled
#'   intercept plus terminal level, before calendar and lag effects).
#' @examples
#' set.seed(1)
#' Y <- matrix(rpois(60, 3), 20, 3)
#' graph <- gls_graph(data.frame(name = letters[1:3]),
#'                    matrix(c(0,1,0, 0,0,1, 0,0,0), 3))
#' # Workflow check only. Use longer chains and inspect diagnostics for inference.
#' cfg <- gls_adaptive_control(n_iter = 12, burn_mcmc = 6, n_chains = 2)
#' fit <- gls_fit_adaptive(Y, graph, train_rows = 2:16, control = cfg)
#' head(gls_discount_summary(fit, margin = "level"))
#' gls_screen(fit)
#' predict(fit, rows = 17:20)$mean
#' @export
gls_fit_adaptive <- function(Y, graph, covariates = NULL, train_rows = NULL,
                             pre_history = NULL, graph_scores = NULL,
                             control = gls_adaptive_control(), max_workers = NULL,
                             checkpoint_dir = NULL, checkpoint_every = 100L,
                             resume = FALSE, lags = NULL, pairs = NULL,
                             lag_counts = NULL, history = NULL, total = NULL,
                             mode_groups = NULL, re_steps = NULL) {
  Y <- .validate_count_matrix(Y)
  k <- ncol(Y)
  cfg <- do.call(gls_adaptive_control, control)
  workers <- .agls_worker_count(cfg$n_chains, max_workers)
  dictionary <- .agls_dictionary(k, lags, pairs)
  delays <- sort(unique(dictionary$lag))
  if (is.null(train_rows)) {
    first <- if (is.null(pre_history) && is.null(lag_counts)) max(delays) + 1 else 1
    if (first > nrow(Y)) stop("Insufficient data for lags.")
    train_rows <- seq.int(first, nrow(Y))
  }
  if (!is.numeric(train_rows) || length(train_rows) < 3L || any(!is.finite(train_rows)) ||
      any(diff(train_rows) != 1) || any(train_rows != floor(train_rows)) ||
      any(train_rows < 1 | train_rows > nrow(Y)))
    stop("train_rows must contain at least three consecutive row indices.")
  tr <- as.integer(train_rows)
  if (!is.null(re_steps)) {
    if (is.null(cfg$re_ar)) stop("re_steps requires a nonzero or learned re_ar.")
    if (!is.numeric(re_steps) || !is.null(dim(re_steps)) || length(re_steps)!=nrow(Y) ||
        any(!is.finite(re_steps)) || any(re_steps!=floor(re_steps) | re_steps<1 | re_steps>.Machine$integer.max))
      stop("re_steps must contain one positive integer per observation row.")
    re_steps <- as.integer(re_steps)
  } else if (!is.null(cfg$re_ar)) re_steps <- rep.int(1L,nrow(Y))
  if (tr[1L] <= max(delays) && is.null(pre_history) && is.null(lag_counts))
    stop("Early training rows require pre_history or lag_counts.")
  if ((cfg$likelihood == "split") == is.null(total))
    stop("Supply total exactly when likelihood is split.")
  if (!is.null(total)) total <- .agls_fit_total(total, Y, tr)
  series <- colnames(Y)
  if (is.null(series)) series <- as.character(graph$edges$name)
  if (!length(series)) series <- as.character(seq_len(k))
  if (length(series) != k || anyNA(series) || anyDuplicated(series))
    stop("Require a unique name for every series.")
  if (!is.null(pre_history)) {
    pre_history <- as.matrix(pre_history)
    if (!is.numeric(pre_history) || ncol(pre_history) != k || nrow(pre_history) < max(delays) ||
        any(!is.finite(pre_history) | pre_history < 0 | pre_history != floor(pre_history)) ||
        (!is.null(colnames(pre_history)) && !identical(colnames(pre_history), series)))
      stop("pre_history must contain counts in series order.")
  }
  if (is.null(covariates)) covariates <- matrix(0, nrow(Y), 0L)
  Q <- as.matrix(covariates)
  if (!is.numeric(Q) || nrow(Q) != nrow(Y) || any(!is.finite(Q)) ||
      (ncol(Q) && any(apply(Q[tr, , drop = FALSE], 2L, sd) == 0)))
    stop("Supply finite covariates with one row per time and no constant training columns.")
  storage.mode(Q) <- "double"
  if (!is.null(history)) {
    if (!is.matrix(history) || !is.numeric(history) || !identical(dim(history), dim(Y)) ||
        any(!is.finite(history)) ||
        (!is.null(colnames(history)) && !identical(colnames(history), series)))
      stop("history must be a finite matrix aligned with Y in series order.")
    storage.mode(history) <- "double"
  }
  if (!is.null(cfg$work_prior) && (!ncol(Q) || sum(Y[tr,])<=0))
    stop("Workstation profile requires calendar inputs and positive training volume.")
  prior <- .agls_graph(graph, series, graph_scores, cfg$graph_weighting, dictionary)
  layout <- .agls_layout(dictionary, k)
  if (is.null(cfg$expanded)) cfg$expanded <- ncol(Q) > 0 || !is.null(history) || !layout$dense
  lags <- .agls_design(Y, tr, pre_history, lag_counts, delays, series, allow_imputed=!is.null(cfg$work_prior))
  constant <- apply(lags$X[tr, , drop = FALSE], 2L, sd) == 0
  lags$X[, constant] <- 0
  d <- list(Y = Y[tr, , drop = FALSE], X = lags$X[tr, , drop = FALSE],
            layout = layout, delays = delays,
            history = if (!is.null(history)) history[tr, , drop = FALSE],
            covariates = Q[tr, , drop = FALSE], precision = prior$precision,
            feature = prior$feature, own = prior$own, rate = prior$rate,
            slab = log(1.5) / qnorm(.975))
  if (!is.null(cfg$re_ar)) d$re_steps <- c(1L,re_steps[tr[-1L]])
  if (!is.null(mode_groups)) {
    if (!identical(cfg$matched,"GLS") || cfg$likelihood!="poisson" ||
        !isTRUE(cfg$expanded) || is.null(history) || !ncol(Q) || sum(d$Y)<=0)
      stop("Mode proposals require expanded matched Poisson GLS with history, calendar and positive volume.")
    .agls_bridge_factory(d,mode_groups)
    d$mode_groups <- mode_groups
  }
  store <- NULL
  if (!is.logical(resume) || length(resume) != 1L || is.na(resume) ||
      (resume && is.null(checkpoint_dir))) stop("resume = TRUE requires checkpoint_dir.")
  if (!is.null(checkpoint_dir)) {
    path <- .gls_checkpoint_directory(checkpoint_dir, checkpoint_every)
    lock <- .gls_checkpoint_lock(file.path(path, "run.lock"))
    on.exit(filelock::unlock(lock), add = TRUE)
    inputs <- list(engine = "adaptive-v3", control = cfg, train_rows = tr, data = d)
    # The old checkpoint keys omitted these entries when disabled.
    if (is.null(cfg$matched)) inputs$control$matched <- NULL
    if (is.null(cfg$level_discount)) inputs$control$level_discount <- NULL
    if (!is.null(cfg$matched)) inputs$engine <- "matched-iid-v1"
    if (!is.null(cfg$matched) && cfg$likelihood == "poisson") inputs$engine <- "matched-flow-v10"
    if (!is.null(cfg$projected_scale)) inputs$engine <- "matched-projected-v1"
    if (!is.null(cfg$innovation_reference)) inputs$engine <- "matched-innovation-v5"
    if (isTRUE(cfg$dynamic_shrinkage)) inputs$engine <- "matched-dynamic-scale-v1"
    if (!is.null(cfg$matched) && cfg$likelihood=="nb") inputs$engine <- "matched-nb-filter-v1"
    if (!is.null(total)) {
      inputs$engine <- "adaptive-split-v2"
      inputs$total <- total
    }
    if (!is.null(cfg$re_ar)) inputs$engine <- "matched-stationary-ar-v1"
    if (!is.null(cfg$level_discount)) inputs$engine <- "matched-level-v1"
    store <- .gls_checkpoint_store(path, NULL, checkpoint_every, checkpoint_every, resume, inputs)
  }
  ids <- seq_len(cfg$n_chains)
  shared <- list(d = d, cfg = cfg, store = store)
  chains <- .agls_map(ids, .agls_train_job, shared, workers)
  .gls_check_chains(chains, ids)
  fit <- list(chains = chains, control = cfg, train_rows = tr, Y = Y, covariates = Q,
              max_workers = workers,
              layout = layout, history = history, lags = lags, constant = constant, series = series, graph = prior,
              pairs = prior$pairs, draw_store = store)
  if (!is.null(cfg$re_ar)) fit$re_steps <- re_steps
  if (!is.null(total)) fit$total <- total
  if (is.null(store)) fit$amplitude <- do.call(rbind, lapply(chains, "[[", "amplitude"))
  class(fit) <- "gls_adaptive_fit"
  if (!is.null(cfg$level_discount)) .agls_warn_boundary(fit)
  fit
}

.agls_lower_band <- function(grid) {
  near <- grid <= min(grid) + .02 + 1e-12
  if (all(near)) near[] <- FALSE
  near
}

.agls_boundary_counts <- function(pars, cfg) {
  count <- function(x, grid) sum(x %in% grid[.agls_lower_band(grid)])
  c(lag = count(pars[, "discount"], cfg$discount_grid),
    level = count(pars[, "level_discount"], cfg$level_discount), n = nrow(pars))
}

.agls_warn_boundary <- function(fit) {
  cfg <- fit$control
  counts <- lapply(fit$chains, function(chain) {
    if (is.null(fit$draw_store)) .agls_boundary_counts(chain$pars, cfg)
    else chain$boundary_counts
  })
  # Only pre-diagnostic checkpoints lack the running totals.
  if (any(vapply(counts, is.null, logical(1))))
    counts <- lapply(.agls_pars(fit), .agls_boundary_counts, cfg = cfg)
  totals <- Reduce(`+`, counts)
  mass <- totals[c("lag", "level")] / totals[["n"]]
  flag <- mass >= .50
  if (any(flag)) {
    lower <- c(min(cfg$discount_grid), min(cfg$level_discount))
    detail <- sprintf("%s %.2f%% within 0.02 of %g", names(mass), 100 * mass, lower)
    warning("Discount at the lower boundary (pooled posterior mass): ",
            paste(detail[flag], collapse = ", "),
            ". Check chain mixing and consider a wider grid.", call. = FALSE)
  }
  invisible(NULL)
}

#' @export
print.gls_adaptive_fit <- function(x, ...) {
  cat(if (is.null(x$control$matched)) "Adaptive GLS" else x$control$matched, " (", x$control$likelihood, "), ", ncol(x$Y), " series, ",
      length(x$train_rows), " training rows, ", length(x$chains), " chains\n", sep = "")
  if (!is.null(x$control$level_discount)) {
    show_grid <- function(key, grid, mass) {
      if (is.null(mass)) mass <- rep(1/length(grid), length(grid))
      cat(key, "discounts", length(grid), "values from", min(grid), "to", max(grid),
          "with base mean", round(sum(grid*mass),4), "\n")
    }
    show_grid("Lag",x$control$discount_grid,x$control$discount_prior)
    show_grid("Level",x$control$level_discount,x$control$level_prior)
  }
  cat("Cross-lag graph contrast", x$graph$contrast, "\n")
  invisible(x)
}

#' @export
summary.gls_adaptive_fit <- function(object, ...) gls_diagnostics(object)

.agls_pars <- function(object) {
  cfg <- object$control
  count <- (cfg$n_iter - cfg$burn_mcmc) %/% cfg$thin
  lapply(object$chains, function(chain) {
    if (is.null(object$draw_store)) return(chain$pars)
    .gls_read_disk_draws(list(chain), object$draw_store$path, cfg, seq_len(count), "pars")$pars
  })
}

#' Posterior frequencies of the lag and common level discounts
#'
#' Tabulate retained draws on the full Cartesian grid, including unvisited
#' combinations. A fixed discount gives one row or column in the grid.
#' Counts use training draws only and do not depend on any forecast rows.
#' Inspect chain-specific frequencies along with [gls_diagnostics()].
#'
#' @param object A [gls_fit_adaptive()] fit with a common log level.
#' @param by_chain If TRUE, tabulate and normalise within each chain.
#' @param margin Use `"joint"` for all pairs, `"lag"` or `"level"` for the
#'   corresponding marginal distribution. Use `"boundary"` for a shortlist
#'   of discounts with substantial mass within 0.02 of their lower bound.
#'   Fixed discounts and grids entirely within that band are excluded.
#' @param boundary_mass Minimum posterior fraction in the lower band
#'   to flag for a wider-grid check. The default includes exactly 50
#'   percent, matching the warning at fit completion for pooled draws.
#'   A custom threshold changes this summary only. No refit is automatic.
#' @return A data frame with the selected grid columns, draws, probability
#'   and, if requested, chain. The base_prior column gives the corresponding
#'   mass before any design tilt. Disk-backed fits read one draw chunk
#'   at a time and retain only scalar summaries. Boundary results give the component,
#'   lower bound, base and posterior probabilities of its lower band.
#'   An empty result means neither support was flagged.
#' @export
gls_discount_summary <- function(object, by_chain = FALSE,
                                 margin = c("joint", "lag", "level", "boundary"),
                                 boundary_mass = .50) {
  margin <- match.arg(margin)
  if (!inherits(object,"gls_adaptive_fit") || is.null(object$control$level_discount))
    stop("Supply a fitted adaptive model with a common level.")
  if (!is.logical(by_chain) || length(by_chain) != 1L || !is.null(dim(by_chain)) || is.na(by_chain))
    stop("by_chain must be TRUE or FALSE.")
  if (!is.numeric(boundary_mass) || length(boundary_mass)!=1L || !is.null(dim(boundary_mass)) ||
      !is.finite(boundary_mass) || boundary_mass<=0 || boundary_mass>1)
    stop("boundary_mass must be a single probability in (0,1].")
  cfg <- object$control
  grid <- expand.grid(discount = cfg$discount_grid, level_discount = cfg$level_discount,
                      KEEP.OUT.ATTRS = FALSE)
  lag_prior <- cfg$discount_prior
  level_prior <- cfg$level_prior
  if (is.null(lag_prior)) lag_prior <- rep(1/length(cfg$discount_grid),length(cfg$discount_grid))
  if (is.null(level_prior)) level_prior <- rep(1/length(cfg$level_discount),length(cfg$level_discount))
  grid$base_prior <- as.vector(outer(lag_prior,level_prior))
  pars <- .agls_pars(object)
  freq <- function(x) {
    idx <- match(x[,"discount"],cfg$discount_grid) +
      length(cfg$discount_grid) * (match(x[,"level_discount"],cfg$level_discount)-1L)
    if (anyNA(idx)) stop("Stored discounts disagree with the fitted grid.")
    n <- tabulate(idx, nrow(grid))
    if (margin == "joint") return(data.frame(grid, draws=n, probability=n/sum(n)))
    cells <- matrix(n, nrow=length(lag_prior))
    if (margin == "boundary") {
      band <- function(component, d, prior, draws) {
        near <- .agls_lower_band(d)
        mass <- sum(draws[near])/sum(draws)
        out <- data.frame(component=component, lower=min(d), base_prior=sum(prior[near]),
                          probability=mass)
        out[mass>=boundary_mass,,drop=FALSE]
      }
      return(rbind(band("lag",cfg$discount_grid,lag_prior,rowSums(cells)),
                   band("level",cfg$level_discount,level_prior,colSums(cells))))
    }
    if (margin == "lag") {
      n <- rowSums(cells)
      return(data.frame(discount=cfg$discount_grid, base_prior=lag_prior,
                        draws=n, probability=n/sum(n)))
    }
    n <- colSums(cells)
    data.frame(level_discount=cfg$level_discount, base_prior=level_prior,
               draws=n, probability=n/sum(n))
  }
  if (!by_chain) return(freq(do.call(rbind,pars)))
  do.call(rbind,lapply(seq_along(pars), function(i) {
    z <- freq(pars[[i]])
    data.frame(chain=rep.int(i,nrow(z)),z)
  }))
}

.agls_diagnostics <- function(object) {
  cfg <- object$control
  pars <- .agls_pars(object)
  fields <- intersect(c("tau", "tau_own", "chi", "tau_graph", "rho", "phi", "q",
                        "tau0", "intercept", "amp_rms", "common_rms", "state_rms",
                        "network_rms", "slope_rms", "varying_rms", "mean_fraction",
                        "discount", "nb_size", "history_slope", "loading_scale", "innovation_ratio"), colnames(pars[[1L]]))
  if (identical(cfg$matched, "RE-GLS")) fields <- c(fields, "sigma", "omega")
  if (!is.null(cfg$level_discount)) {
    fields <- c(fields,"level_last","baseline_last")
    if (length(cfg$level_discount)>1L) fields <- c(fields,"level_discount")
  }
  if (identical(cfg$re_ar,"learn")) fields <- c(fields,"re_phi")
  if (identical(cfg$work_prior,"graph")) fields <- setdiff(fields,c("omega","common_rms"))
  if (!is.null(cfg$graph_ar)) fields <- setdiff(fields, "rho")
  if (!is.null(cfg$level_ar)) fields <- setdiff(fields, "phi")
  if (identical(cfg$likelihood, "split")) fields <- setdiff(fields, c("q", "common_rms"))
  if (!any(object$graph$own)) fields <- setdiff(fields, "tau_own")
  if (all(object$graph$own)) fields <- setdiff(fields, "tau")
  if (object$graph$delta == 0) fields <- setdiff(fields, "chi")
  if (length(cfg$discount_grid) == 1L) fields <- setdiff(fields, "discount")
  do.call(rbind, lapply(fields, function(key) {
    x <- do.call(cbind, lapply(pars, function(p) p[, key]))
    valid <- ncol(x) >= 2L && nrow(x) >= 8L && all(apply(x, 2L, sd) > 0)
    data.frame(parameter = key, mean = mean(x), sd = sd(c(x)),
               Rhat = if (valid) posterior::rhat(x) else NA_real_,
               ESS_bulk = if (valid) posterior::ess_bulk(x) else NA_real_,
               ESS_tail = if (valid) posterior::ess_tail(x) else NA_real_)
  }))
}
