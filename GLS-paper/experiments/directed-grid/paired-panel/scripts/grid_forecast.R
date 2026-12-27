grid_shape_schedule <- function(Y, train_rows, cfg) {
  bdynets:::.gls_study_choose_r_nb_time(Y, cfg, train_rows)
}

# The stream is indexed only by the base forecast seed and posterior draw.
# Variable RNG consumption by a later observation cannot affect the next draw.
grid_forecast_draw_seed <- function(seed, draw_id) {
  as.integer(1 + ((as.double(seed) - 1 + 104729 * (as.double(draw_id) - 1)) %% 2147483646))
}

# Smallest integer k with mean_s P(Pois(lambda_s) <= k) >= 0.5.
predictive_medians <- function(lambda) {
  apply(lambda, c(1L, 2L), function(draws) {
    lower <- 0L
    upper <- max(0, ceiling(max(draws)))
    while (lower < upper) {
      middle <- floor((lower + upper) / 2)
      if (mean(ppois(middle, draws)) >= 0.5) upper <- middle else lower <- middle + 1L
    }
    lower
  })
}

# Shared one-step predictor. The count at time t is used only after its prediction.
grid_predictor <- function(fit, here, rolling, ids, seed,
                           rows = c(fit$split$validation, fit$split$test)) {
  y <- fit$Y[rows, , drop = FALSE]
  storage.mode(y) <- "double"
  k <- ncol(y)
  n <- nrow(y)
  x <- fit$X[rows, , drop = FALSE]
  q <- fit$covariates[rows, , drop = FALSE]
  cfg <- fit$control
  static <- fit$method %in% c("static_physical","adaptive_static_physical")
  coords <- cbind(fit$pairs$source, fit$pairs$target)
  project <- function(coef) {
    B <- matrix(0, k, k)
    B[coords] <- coef
    x %*% B
  }
  baseline <- lapply(ids, function(s) {
    gamma <- matrix(fit$gamma[s,,,drop = TRUE], nrow = k)
    sweep(q %*% t(gamma), 2L, fit$alpha[s, ], "+")
  })
  if (!static && is.null(fit$nb_size)) {
    shape <- rolling$grid_shape_schedule(fit$Y[seq_len(max(rows)), , drop = FALSE], fit$split$train, cfg)
    if (!is.null(fit$r_nb_t)) stopifnot(identical(as.double(fit$r_nb_t), shape[fit$split$train]))
    rn <- shape[rows]
  }
  function(d) {
    result <- array(NA_real_, c(n, k, length(ids)))
    no_network <- !any(d != 0)
    for (i in seq_along(ids)) {
      s <- ids[i]
      offset <- baseline[[i]]
      if (!no_network) offset <- offset + project(d * fit$theta_bar[s, ])
      if (static || no_network) {
        result[,,i] <- exp(pmin(pmax(offset, cfg$intensity_lower), cfg$intensity_upper))
      } else {
        H <- project(d * fit$L[s,,1L])
        set.seed(rolling$grid_forecast_draw_seed(seed, s))
        result[,,i] <- bdynets:::.gls_study_roll(y, H, offset,
          if (is.null(fit$nb_size)) rn else fit$nb_size[s], fit$final_beta[s, 1L],
          fit$ref_m_T[s, 1L], fit$ref_C_T[s, 1L, 1L], fit$discount[s], cfg)
      }
    }
    result
  }
}
