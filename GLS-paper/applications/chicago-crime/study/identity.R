# Fixed-state sensitivity of the existing Chicago forecasts to neighbor identity.
# All alternatives are scored at the original pre-assimilation state. They never
# supply an alternative observation, filter update or fitted baseline.
chicago_identity <- function(fit, forecast, model, d = NULL, raw) {
  cfg <- fit$control
  P <- fit$pairs
  k <- 552L
  post <- 37:60
  test <- 13:24
  rows <- post[test]
  months <- as.character(forecast$dates[test])
  stopifnot(model %in% c("GLS", "Adaptive GLS", "GLSS"), cfg$factor_dim == 1L,
            identical(dim(raw), c(72L, k)), all(raw[13:72, ] == fit$Y),
            identical(fit$train_rows, 1:36), identical(fit$lags, 1:2),
            all(P$predictor == P$source + k * (P$lag - 1L)), nrow(P) == 6416L,
            identical(dim(forecast$m), c(24L, k)), identical(dim(forecast$lp), c(24L, k)),
            identical(months, sprintf("2015-%02d-01", 1:12)),
            all(forecast$obs == raw[49:72, ]), all(is.finite(forecast$lp)),
            is.null(d) || (length(d) == nrow(P) && all(is.finite(d) & d >= 0)))
  if (!is.null(d)) d <- as.numeric(d)
  if (model != "GLSS") stopifnot(is.null(d))
  mult <- if (is.null(d)) rep(1, nrow(P)) else d

  # Center unstandardized source log counts by lag. Remove identity via
  # sum_j b_j (x_j - mean(x)), with b_j = d_j * theta_j / training_sd_j.
  # A constant-history source has slope zero, but remains in the neighborhood.
  logged <- cbind(log1p(raw[12:71, ]), log1p(raw[11:70, ]))
  x <- sweep(logged, 2L, colMeans(logged[1:36, ]), "-")
  scale <- apply(logged[1:36, ], 2L, sd)
  inv <- numeric(length(scale))
  active <- scale >= 1e-8
  inv[active] <- 1 / scale[active]
  stopifnot(sum(!active) == 2L, max(abs(sweep(x, 2L, inv, "*") - fit$X)) < 1e-10)
  degree <- rowSums(fit$graph$A > 0)
  stopifnot(all(degree > 0), sum(degree == 1) == 3L, degree[365] == 8)
  groups <- lapply(1:2, function(h) {
    j <- which(P$lag == h & P$target != P$source)
    j <- j[order(P$target[j], P$source[j])]
    a <- P$target[j]
    stopifnot(length(j) == 2656L, all(tabulate(a, k) == degree),
              all(fit$graph$A[cbind(a, P$source[j])] == 1),
              !anyDuplicated(P[c("target", "source")][j, ]))
    u <- t(x[rows, P$predictor[j], drop = FALSE])
    centered <- u - (rowsum(u, a, reorder = FALSE) / degree)[a, , drop = FALSE]
    stopifnot(max(abs(rowsum(centered, a, reorder = FALSE))) < 1e-10)
    list(j = j, a = a, z = centered * inv[P$predictor[j]])
  })
  remove_identity <- function(group, B, L, state) {
    b <- B[group$j] + tcrossprod(L[group$j], state)
    t(rowsum(group$z * b, group$a, reorder = FALSE))
  }

  src <- c(364L, 541L)
  focal <- vapply(src, function(j)
    which(P$target == 365L & P$source == j & P$lag == 1L), integer(1))
  obs <- logged[rows, src]
  stopifnot(all(active[src]), all(colSums(raw[13:48, src]) == 47))
  nb <- which(fit$graph$A[365, ] > 0)
  swapped <- logged[rows, 1:k]
  swapped[, src] <- obs[, 2:1]
  neighbor_mean_error <- max(abs(rowMeans(swapped[, nb]) - rowMeans(logged[rows, nb])))
  swapped[, src[1]] <- log(2)
  swapped[, src[2]] <- 0
  before <- rowMeans(swapped[, nb])
  swapped[, src] <- swapped[, rev(src)]
  neighbor_mean_error <- max(neighbor_mean_error, abs(before - rowMeans(swapped[, nb])))
  stopifnot(neighbor_mean_error < 1e-12)

  # Use the package's actual forecasting code, with the pre-update draw added
  # to the return list of a local copy. No extra random variate is generated.
  step <- bdynets:::forecast_factor_step
  expr <- as.list(body(step))
  last <- length(expr)
  stopifnot(identical(expr[[last]], quote(list(eta = eta, beta = updated, ref = ref))))
  expr[[last]] <- quote(list(eta = eta, beta = updated, ref = ref, issued = bp))
  body(step) <- as.call(expr)
  design <- bdynets:::.gls_general_prediction_design
  Q <- fit$covariates[post, , drop = FALSE]
  X <- fit$X[post, , drop = FALSE]
  if (model == "Adaptive GLS") {
    # Match baseline.R including the trailing-year effect at issuance.
    stopifnot(ncol(Q) == 4L, all(Q[, 4] == post))
    hist <- log1p(t(vapply(1:60, function(t) colMeans(raw[t:(t+11L), ]), numeric(k))))
    recent <- hist - mean(hist[1:36, ])
    env <- new.env(parent = environment(design))
    env$baseline_general <- function(alpha, gamma, Q) {
      stopifnot(all(gamma[, 4] == gamma[1, 4]))
      bdynets:::baseline_general(alpha, gamma[, 1:3, drop = FALSE], Q[, 1:3, drop = FALSE]) +
        recent[Q[, 4], , drop = FALSE] * gamma[1, 4]
    }
    environment(design) <- env
  } else stopifnot(ncol(Q) == 3L)
  rn <- vapply(post, function(tt) bdynets:::r_nb_from_previous(fit$Y[tt - 1L, ], cfg), 0.0)
  cid <- bdynets:::.gls_general_chain_ids(fit)
  n <- if (is.null(forecast$draws)) cfg$predictive_draws else forecast$draws
  stopifnot(n > 0, n <= length(cid))
  label <- paste("formal", fit$signal)
  ids <- bdynets:::.gls_general_draw_indices(cid, n, bdynets:::method_seed("general prediction", label, cfg))
  chains <- split(seq_along(ids), factor(cid[ids], levels = seq_len(cfg$n_chains)))
  stopifnot(length(ids) == n, !is.unsorted(ids, strictly = TRUE),
            all(lengths(chains) == n / cfg$n_chains),
            identical(as.integer(unlist(chains)), seq_along(ids)))
  # Accumulate log-sums and rate sums online instead of holding three cubes.
  truth <- forecast$obs[test, , drop = FALSE]
  mass <- function(rate,size) matrix(if (is.null(size)) dpois(truth,rate,log=TRUE) else
    dnbinom(truth,size=size,mu=rate,log=TRUE), 12L)
  add_log <- function(old, z) pmax(old, z) + log1p(exp(-abs(old - z)))
  rate <- function(eta) exp(pmax(-15, pmin(12, eta)))
  both_sum <- lag1_sum <- matrix(0, 12L, k)
  both_log <- lag1_log <- replay_log <- matrix(-Inf, 12L, k)
  dif <- ratio <- array(NA_real_, c(12L, 2L, n))
  check <- matrix(0, 24L, k)
  chain_error <- degree_error <- 0
  set.seed(bdynets:::method_seed("general factor forecast", label, cfg))
  for (ch in seq_along(chains)) {
    ix <- chains[[ch]]
    rng <- get(".Random.seed", envir = .GlobalEnv)
    v <- bdynets:::.gls_general_draw_view(fit, ids[ix], bdynets:::.gls_general_prediction_fields)
    stopifnot(identical(get(".Random.seed", envir = .GlobalEnv), rng))
    running <- matrix(0, 24L, k)
    for (s in seq_along(ix)) {
      size <- v$nb_size[s]
      beta <- v$final_beta[s, ]
      ref <- bdynets:::stored_reference(v, s)
      discount <- bdynets:::stored_discount(v, s)
      evolution <- bdynets:::stored_evolution(v)
      B <- v$B[s, ]
      L <- v$L[s, , 1L]
      design_s <- design(X, Q, P, v$alpha[s, ], v$gamma[s, , ], B, matrix(L, ncol = 1L), d)
      eta <- matrix(0, 24L, k)
      state <- numeric(24L)
      for (t in seq_along(post)) {
        z <- step(beta, ref, discount, evolution, matrix(design_s$H[t, , ], k, 1L),
                  design_s$base[t, ], fit$Y[post[t], ], if (is.null(size)) rn[t] else size, cfg$reference_backend)
        eta[t, ] <- z$eta
        state[t] <- z$issued
        beta <- z$beta
        ref <- z$ref
      }
      lambda <- rate(eta)
      dim(lambda) <- dim(eta)
      running <- running + lambda
      eta <- eta[test, ]
      state <- state[test]
      B <- mult * B
      L <- mult * L
      # Keep the full baseline, own terms and state. Only the direct incoming
      # contributions of the specified lag(s) are replaced.
      lag1 <- eta - remove_identity(groups[[1]], B, L, state)
      both <- lag1 - remove_identity(groups[[2]], B, L, state)
      degree_error <- max(degree_error, abs(eta[, degree == 1] - both[, degree == 1]),
                          abs(eta[, degree == 1] - lag1[, degree == 1]))
      lag1 <- matrix(rate(lag1), 12L)
      both <- matrix(rate(both), 12L)
      both_sum <- both_sum + both
      lag1_sum <- lag1_sum + lag1
      both_log <- add_log(both_log, mass(both,size))
      lag1_log <- add_log(lag1_log, mass(lag1,size))
      replay_log <- add_log(replay_log, mass(lambda[test, ],size))
      # The focal swap acts on raw log counts, keeping both training centers.
      slopes <- (B[focal] + tcrossprod(L[focal], state)) * inv[src]
      actual <- eta[, 365L]
      zero <- actual - slopes[1, ] * obs[, 1] - slopes[2, ] * obs[, 2]
      one <- rate(zero + log(2) * slopes[1, ])
      other <- rate(zero + log(2) * slopes[2, ])
      swapped_rate <- rate(actual + (obs[, 2] - obs[, 1]) * (slopes[1, ] - slopes[2, ]))
      dif[, , ix[s]] <- cbind(one - other, rate(actual) - swapped_rate)
      ratio[, , ix[s]] <- cbind(one / other, rate(actual) / swapped_rate)
    }
    check <- check + running
    if (!is.null(forecast$means)) chain_error <- max(chain_error,
        abs(running / length(ix) - forecast$means[[ch]]))
    rm(v)
  }
  mean_error <- max(abs(check / n - forecast$m))
  log_error <- max(abs(replay_log - log(n) - forecast$lp[test, ]))
  stopifnot(mean_error < 1e-8, chain_error < 1e-8, log_error < 1e-8,
            degree_error == 0, all(dif[obs[, 1] == obs[, 2], 2L, ] == 0),
            all(is.finite(dif)), all(is.finite(ratio)))
  summarize <- function(index) {
    do.call(rbind, lapply(1:2, function(j) {
      x <- matrix(dif[, j, index], 12L)
      r <- matrix(ratio[, j, index], 12L)
      limits <- function(y) t(apply(y, 1L, stats::quantile, c(.025, .5, .975), names = FALSE))
      a <- limits(x)
      b <- limits(r)
      data.frame(model = model, month = months, scenario = c("1 vs 0", "observed")[j],
        mean_difference = rowMeans(x), lower = a[, 1], upper = a[, 3],
        prob_positive = rowMeans(x > 0), median_ratio = b[, 2],
        ratio_lower = b[, 1], ratio_upper = b[, 3])
    }))
  }
  delta <- function(avg, lp, ii = seq_len(12L)) {
    scopes <- list(All = seq_len(k), "Degree >= 2" = which(degree >= 2))
    do.call(rbind, lapply(names(scopes), function(scope) {
      jj <- scopes[[scope]]
      base_err <- forecast$m[test[ii], jj] - truth[ii, jj]
      alt_err <- avg[ii, jj] - truth[ii, jj]
      data.frame(model = model, scope = scope,
        delta_RMSE = sqrt(mean(base_err^2)) - sqrt(mean(alt_err^2)),
        delta_MAE = mean(abs(base_err)) - mean(abs(alt_err)),
        delta_NLPD = mean(lp[ii, jj] - forecast$lp[test[ii], jj]))
    }))
  }
  avg <- both_sum / n
  lp <- both_log - log(n)
  avg1 <- lag1_sum / n
  lp1 <- lag1_log - log(n)
  monthly <- do.call(rbind, lapply(seq_along(months), function(i) {
    rbind(data.frame(month = months[i], removal = "Both lags", delta(avg, lp, i)),
          data.frame(month = months[i], removal = "Lag 1", delta(avg1, lp1, i)))
  }))
  # Compact cell-level means help identify whether a handful of large
  # predictions drive the panel score. Columns follow the raw matrix order.
  cells <- data.frame(model = model, month = rep(months, k),
    group = rep(seq_len(k), each = length(months)), degree = rep(degree, each = length(months)),
    observed = as.vector(truth), full_mean = as.vector(forecast$m[test, ]),
    averaged_mean = as.vector(avg), lag1_averaged_mean = as.vector(avg1),
    full_log_mass = as.vector(forecast$lp[test, ]),
    averaged_log_mass = as.vector(lp), lag1_averaged_log_mass = as.vector(lp1))
  list(focal = summarize(seq_len(n)),
       focal_chain = do.call(rbind, lapply(seq_along(chains), function(i)
         data.frame(chain = i, summarize(chains[[i]])))),
       identity = delta(avg, lp), identity_lag1 = delta(avg1, lp1),
       identity_monthly = monthly, identity_cells = cells,
       identity_check = data.frame(model = model, mean_error = mean_error,
         log_error = log_error, chain_error = chain_error, degree_one_error = degree_error,
         neighbor_mean_error = neighbor_mean_error))
}
