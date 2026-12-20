# One replicate contains four count panels, each used by all six fits.
# B and L multiply (log1p(Y) - log1p(m)) / 0.5.  The RMS match is on
# this common scale over training times, before fitting or seeing counts.
# truth_theta and truth_baseline instead use the fitted lag transformation
# of each panel, as required by grid_score_fit().
pilot_panels <- function(replicate, scripts) {
  stopifnot(is.numeric(replicate), length(replicate) == 1L, is.finite(replicate),
            replicate == as.integer(replicate), replicate %in% 1:10)
  replicate <- as.integer(replicate)
  grid <- new.env(parent = environment(pilot_panels))
  sys.source(file.path(scripts, "generate_grid.R"), envir = grid)
  seed <- 128000000L + 104729L * replicate
  sub_seed <- function(label) grid$study("seed")("pilot overlap", label, list(seed = seed))
  # Make panel generation independent of caller RNG settings and task order.
  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (is.null(old_seed)) rm(".Random.seed", envir = globalenv())
    else assign(".Random.seed", old_seed, envir = globalenv())
  })
  set.seed(seed, "Mersenne-Twister", "Inversion", "Rejection")
  d <- grid$grid_template(seed)
  tr <- grid$split_grid$train
  f <- d$factor - mean(d$factor[tr])
  d$factor <- f / sqrt(mean(f[tr]^2))
  p <- d$pairs
  ix <- d$links$mixed
  self <- ix[seq_len(d$k)]
  cross <- ix[-seq_len(d$k)]
  q <- 0.15
  # Use equal cross-link strength at every distance. The template supplies
  # the heterogeneous, constant self effects and lag signs across all cases.
  size <- q * c(d$size[seq_len(d$k)], rep(1, length(cross)))
  set.seed(sub_seed("loadings"))
  loading_sign <- c(numeric(d$k), sample(rep(c(-1, 1), length(cross)/2)))
  cases <- c("static", "complete", "partial", "disjoint")
  types <- matrix("inactive", nrow(p), length(cases), dimnames = list(NULL, cases))
  types[self, ] <- "self"
  types[cross, "static"] <- "persistent"
  types[cross, "complete"] <- "both"
  # In each stratum the same pure effects persist as overlap decreases.
  # Each nonstatic case allocates half the cross-link energy to each component.
  set.seed(sub_seed("overlap"))
  for (rows in split(cross, p$pair_class[cross], drop = TRUE)) {
    stopifnot(length(rows) %% 4L == 0L)
    rows <- sample(rows)
    types[rows, "partial"] <- rep(c("persistent", "dynamic", "both", "both"),
                                   length.out = length(rows))
    types[rows, "disjoint"] <- rep(c("persistent", "dynamic"), length.out = length(rows))
  }
  noise_seed <- sub_seed("innovations")
  noise <- grid$grid_noise(noise_seed, d$k)
  at <- as.matrix(p[c("target", "source")])
  panels <- lapply(cases, function(case) {
    type <- types[ix, case]
    amplitude <- size / sqrt(1 + (type == "both"))
    B <- L <- matrix(0, d$k, d$k)
    B[at[ix, ]] <- amplitude * d$sign * (type != "dynamic")
    L[at[ix, ]] <- amplitude * loading_sign * (type %in% c("both", "dynamic"))
    # A time-uniform bound for the absolute log-lag coefficients. Stop on
    # unstable designs or numerics without replacing an unfavorable panel.
    bound <- (abs(B) + max(abs(d$factor)) * abs(L)) / d$scale
    radius <- max(Mod(eigen(bound, only.values = TRUE)$values))
    if (!is.finite(radius) || radius >= 1)
      stop("Unstable lag bound in replicate ", replicate, ", ", case)
    # Keep the same intercept, calendar, prehistory and Poisson uniforms.
    fixed <- sweep(d$season, 2L, d$alpha, "+")
    pre <- last <- qpois(noise$initial, d$means)
    Y <- lambda <- matrix(0, nrow(fixed), d$k, dimnames = list(NULL, d$graph$edges$name))
    for (t in seq_len(nrow(Y))) {
      x <- (log1p(last) - d$center) / d$scale
      mu <- exp(fixed[t, ] + as.numeric((B + d$factor[t] * L) %*% x))
      if (any(!is.finite(mu) | mu <= 0 | mu > 1e5))
        stop("Invalid intensity in replicate ", replicate, ", ", case, " at time ", t)
      lambda[t, ] <- mu
      Y[t, ] <- last <- qpois(noise$u[t, ], mu)
    }
    raw_x <- log1p(rbind(pre, head(Y, -1L)))
    std <- grid$study("standardize_from_train")(raw_x, tr)
    theta <- B[at] + outer(L[at], d$factor)
    theta_fit <- theta * (std$scale[p$source] / d$scale)
    # The changed centering moves a time-dependent offset to the baseline.
    shift <- (std$center - d$center) / d$scale
    baseline <- sweep(fixed, 2L, as.numeric(B %*% shift), "+") +
      outer(d$factor, as.numeric(L %*% shift))
    list(case_id = case, signal = q, graph = d$graph, pairs = p, Y = Y, covariates = d$Q,
         pre_history = matrix(pre, nrow = 1L, dimnames = list(NULL, colnames(Y))),
         split = grid$split_grid, truth_type = types[, case], truth_lambda = lambda,
         truth_theta = theta_fit, truth_baseline = baseline,
         generator = list(B = B, L = L, alpha = d$alpha, gamma = d$gamma, phase = d$phase,
                          factor = d$factor, center = d$center, scale = d$scale, means = d$means),
         metadata = list(seed = seed, replicate = replicate, final_noise_seed = noise_seed,
                         gain = 1, lag_radius_bound = radius,
                         train_center = std$center, train_scale = std$scale,
                         truth_scale = "training-standardized log1p lag"))
  })
  setNames(panels, cases)
}
