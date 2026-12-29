#' Configure adaptive GLS
#'
#' @param n_iter,burn_mcmc Total sweeps per chain and initial sweeps discarded.
#' @param thin Save every thin-th sweep after warm-up.
#' @param n_chains Number of independently seeded chains.
#' @param seed Nonnegative base seed.
#' @param center_sweeps Number of initial warm-up sweeps that remove
#'   receiver averages from the loading rows before updating them. Set zero
#'   for unrestricted initialization. This cannot extend beyond warm-up.
#' @param interweave Include the joint level and factor, common lag shift
#'   and noncentered level transitions. FALSE with center_sweeps = 0
#'   reproduces the original unrestricted rank-one pilot sampler.
#' @param discount_grid Distinct discounts strictly between zero and one,
#'   with equal prior mass.
#' @param dynamic_loading_scale Positive prior SD ratio of the loading
#'   to the static coefficient within a pair.
#' @param graph_weighting Learn a cross-lag graph gradient. Setting FALSE
#'   retains the graph random effects and both lag scales.
#' @param likelihood Observation distribution, Poisson or negative binomial.
#' @param nb_size_prior For NB, "kowal", "epinow2", or a named vector
#'   with positive median and log_sd as in [gls_control()].
#' @param progress_every Report progress at this interval, or zero for silence.
#' @return Validated options for [gls_fit_adaptive()]. The iteration defaults
#'   do not guarantee convergence. Inspect [gls_diagnostics()] across chains.
#' @export
gls_adaptive_control <- function(n_iter = 2000L, burn_mcmc = n_iter %/% 2L,
                                 thin = 1L, n_chains = 4L, seed = 2026L,
                                 center_sweeps = min(30L, burn_mcmc %/% 2L),
                                 interweave = TRUE, discount_grid = c(.90, .95, .98, .995),
                                 dynamic_loading_scale = .25, graph_weighting = TRUE,
                                 likelihood = c("poisson", "nb"),
                                 nb_size_prior = if (likelihood == "nb") "kowal" else NULL,
                                 progress_every = 0L) {
  likelihood <- match.arg(likelihood)
  cfg <- list(n_iter = n_iter, burn_mcmc = burn_mcmc, thin = thin, n_chains = n_chains,
              seed = seed, center_sweeps = center_sweeps, progress_every = progress_every)
  for (key in names(cfg)) {
    cfg[[key]] <- .agls_integer(cfg[[key]], key, as.integer(key %in% c("n_iter", "thin", "n_chains")))
  }
  if (cfg$n_iter - cfg$burn_mcmc < thin || center_sweeps > burn_mcmc)
    stop("Require center_sweeps <= burn_mcmc and at least one saved draw per chain.")
  if (as.double(seed) + n_chains + 14 > .Machine$integer.max)
    stop("Seed too large for independent chains.")
  if (!is.numeric(discount_grid) || !length(discount_grid) || anyDuplicated(discount_grid) ||
      any(!is.finite(discount_grid) | discount_grid <= 0 | discount_grid >= 1))
    stop("discount_grid must contain distinct discounts in (0, 1).")
  if (!is.numeric(dynamic_loading_scale) || length(dynamic_loading_scale) != 1L ||
      !is.finite(dynamic_loading_scale) || dynamic_loading_scale <= 0)
    stop("dynamic_loading_scale must be positive.")
  if (!is.logical(graph_weighting) || length(graph_weighting) != 1L || is.na(graph_weighting))
    stop("graph_weighting must be TRUE or FALSE.")
  if (!is.logical(interweave) || length(interweave) != 1L || is.na(interweave))
    stop("interweave must be TRUE or FALSE.")
  .gls_validate_size_prior(nb_size_prior)
  if ((likelihood == "nb") == is.null(nb_size_prior))
    stop("likelihood conflicts with nb_size_prior.")
  c(cfg, list(interweave = interweave, discount_grid = as.numeric(discount_grid),
              dynamic_loading_scale = unname(dynamic_loading_scale),
              graph_weighting = graph_weighting, likelihood = likelihood,
              nb_size_prior = nb_size_prior))
}

.agls_integer <- function(x, key, lower = 0L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < lower ||
      x > .Machine$integer.max || x != floor(x))
    stop(key, " must be an integer >= ", lower, ".", call. = FALSE)
  as.integer(x)
}

# The correlation is shared by the Gaussian field and the scale copula.
# Scores for ordered lag pairs may be asymmetric even though K is symmetric.
.agls_graph <- function(graph, series, scores, weighting) {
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
  pairs <- data.frame(pair_id = seq_len(k * k), target = rep(seq_len(k), each = k),
                      source = rep(seq_len(k), k), lag = 1L)
  cross <- pairs$target != pairs$source
  feature <- numeric(k * k)
  x <- scores[cbind(pairs$target, pairs$source)][cross]
  if (weighting && diff(range(x)) > 1e-10)
    feature[cross] <- (x - mean(x)) / sqrt(mean((x - mean(x))^2))
  delta <- unname(diff(quantile(feature[cross], c(.1, .9))))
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
#' The model combines a common AR level, a centered graph AR field and a
#' single dynamic factor in the lag coefficients. Every ordered pair has
#' a static coefficient B and a loading L, with slope `B + L * beta[t]`.
#' The Poisson sampler uses the count likelihood directly. The optional NB
#' extension draws a common size and fresh gamma exposures each sweep.
#'
#' @details Own and cross lags have independent unit half-Cauchy global
#'   scales and a shared local half-Cauchy scale for each pair's B and L.
#'   The cross-lag SD also contains exp(chi * g), where g is centered and
#'   scaled to unit RMS over cross pairs. For the 90th to 10th percentile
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
#'   By default the first row provides history unless pre_history is given.
#' @param pre_history Optional preceding counts in series order. Required
#'   to train on row one.
#' @param graph_scores Optional finite target-by-source matrix. Higher scores
#'   favor weaker cross-lag shrinkage. The diagonal is ignored.
#' @param control List of options from [gls_adaptive_control()].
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
#'   block in b contains its intercept then its static source slopes. Matrix
#'   ell stores loadings in pair order, beta includes time zero, pars holds
#'   scalar summaries and terminal states, and amplitude records slope RMS
#'   over the training rows. Use [gls_screen()] for directed links and
#'   [predict.gls_adaptive_fit()] for rolling forecasts.
#' @examples
#' set.seed(1)
#' Y <- matrix(rpois(60, 3), 20, 3)
#' graph <- gls_graph(data.frame(name = letters[1:3]),
#'                    matrix(c(0,1,0, 0,0,1, 0,0,0), 3))
#' # Workflow check only. Use longer chains and inspect diagnostics for inference.
#' cfg <- gls_adaptive_control(n_iter = 12, burn_mcmc = 6, n_chains = 2)
#' fit <- gls_fit_adaptive(Y, graph, train_rows = 2:16, control = cfg)
#' gls_screen(fit)
#' predict(fit, rows = 17:20)$mean
#' @export
gls_fit_adaptive <- function(Y, graph, covariates = NULL, train_rows = NULL,
                             pre_history = NULL, graph_scores = NULL,
                             control = gls_adaptive_control(), max_workers = NULL,
                             checkpoint_dir = NULL, checkpoint_every = 100L,
                             resume = FALSE) {
  Y <- .validate_count_matrix(Y)
  k <- ncol(Y)
  cfg <- do.call(gls_adaptive_control, control)
  workers <- .agls_worker_count(cfg$n_chains, max_workers)
  if (is.null(train_rows))
    train_rows <- seq.int(if (is.null(pre_history)) 2L else 1L, nrow(Y))
  if (!is.numeric(train_rows) || length(train_rows) < 3L || any(!is.finite(train_rows)) ||
      any(diff(train_rows) != 1) || any(train_rows != floor(train_rows)) ||
      any(train_rows < 1 | train_rows > nrow(Y)))
    stop("train_rows must contain at least three consecutive row indices.")
  tr <- as.integer(train_rows)
  if (tr[1L] == 1L && is.null(pre_history)) stop("Row one requires pre_history.")
  series <- colnames(Y)
  if (is.null(series)) series <- as.character(graph$edges$name)
  if (!length(series)) series <- as.character(seq_len(k))
  if (length(series) != k || anyNA(series) || anyDuplicated(series))
    stop("Require a unique name for every series.")
  if (!is.null(pre_history)) {
    pre_history <- as.matrix(pre_history)
    if (!is.numeric(pre_history) || any(!is.finite(pre_history) | pre_history != floor(pre_history)) ||
        (!is.null(colnames(pre_history)) && !identical(colnames(pre_history), series)))
      stop("pre_history must contain counts in series order.")
  }
  if (is.null(covariates)) covariates <- matrix(0, nrow(Y), 0L)
  Q <- as.matrix(covariates)
  if (!is.numeric(Q) || nrow(Q) != nrow(Y) || any(!is.finite(Q)) ||
      (ncol(Q) && any(apply(Q[tr, , drop = FALSE], 2L, sd) == 0)))
    stop("Supply finite covariates with one row per time and no constant training columns.")
  storage.mode(Q) <- "double"
  prior <- .agls_graph(graph, series, graph_scores, cfg$graph_weighting)
  lags <- gls_lag_predictors(Y, tr, pre_history)
  constant <- apply(lags$X[tr, , drop = FALSE], 2L, sd) == 0
  lags$X[, constant] <- 0
  d <- list(Y = Y[tr, , drop = FALSE], X = lags$X[tr, , drop = FALSE],
            covariates = Q[tr, , drop = FALSE], precision = prior$precision,
            feature = prior$feature, own = prior$own, rate = prior$rate,
            slab = log(1.5) / qnorm(.975))
  store <- NULL
  if (!is.logical(resume) || length(resume) != 1L || is.na(resume) ||
      (resume && is.null(checkpoint_dir))) stop("resume = TRUE requires checkpoint_dir.")
  if (!is.null(checkpoint_dir)) {
    path <- .gls_checkpoint_directory(checkpoint_dir, checkpoint_every)
    lock <- .gls_checkpoint_lock(file.path(path, "run.lock"))
    on.exit(filelock::unlock(lock), add = TRUE)
    inputs <- list(engine = "adaptive-v1", control = cfg, train_rows = tr, data = d)
    store <- .gls_checkpoint_store(path, NULL, checkpoint_every, checkpoint_every, resume, inputs)
  }
  ids <- seq_len(cfg$n_chains)
  shared <- list(d = d, cfg = cfg, store = store)
  chains <- .agls_map(ids, .agls_train_job, shared, workers)
  .gls_check_chains(chains, ids)
  fit <- list(chains = chains, control = cfg, train_rows = tr, Y = Y, covariates = Q,
              max_workers = workers,
              lags = lags, constant = constant, series = series, graph = prior,
              pairs = prior$pairs, draw_store = store)
  if (is.null(store)) fit$amplitude <- do.call(rbind, lapply(chains, "[[", "amplitude"))
  structure(fit, class = "gls_adaptive_fit")
}

#' @export
print.gls_adaptive_fit <- function(x, ...) {
  cat("Adaptive GLS (", x$control$likelihood, "), ", ncol(x$Y), " series, ",
      length(x$train_rows), " training rows, ", length(x$chains), " chains\n", sep = "")
  cat("Cross-lag graph contrast", x$graph$contrast, "\n")
  invisible(x)
}

#' @export
summary.gls_adaptive_fit <- function(object, ...) gls_diagnostics(object)

.agls_diagnostics <- function(object) {
  cfg <- object$control
  count <- (cfg$n_iter - cfg$burn_mcmc) %/% cfg$thin
  pars <- lapply(object$chains, function(chain) {
    if (is.null(object$draw_store)) return(chain$pars)
    .gls_read_disk_draws(list(chain), object$draw_store$path, cfg, seq_len(count), "pars")$pars
  })
  fields <- intersect(c("tau", "tau_own", "chi", "tau_graph", "rho", "phi", "q",
                        "tau0", "intercept", "amp_rms", "common_rms", "state_rms",
                        "network_rms", "slope_rms", "varying_rms", "mean_fraction",
                        "discount", "nb_size"), colnames(pars[[1L]]))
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
