# Annual descriptive DSS for the continuous vanilla GLS fit. Match the
# workstation retrospective criterion. No observed outcome is scored here.
annual_dss <- function(fit, s) {
  d <- s$d
  pairs <- s$pairs
  cfg <- fit$control
  stopifnot(length(d$test) == 0L, nrow(d$Y) == 2080L, ncol(d$Y) == 24L,
            nrow(pairs) == 636L, identical(pairs, fit$pairs),
            identical(sort(unique(pairs$lag)), c(1L, 2L, 3L, 4L, 8L, 56L)),
            identical(cfg$affinity_model, "graph_laplace"),
            !identical(cfg$baseline_pooling, "adaptive"),
            cfg$dss_weight %in% c("fisher","intensity"), cfg$factor_dim == 1L)
  cid <- bdynets:::.gls_general_chain_ids(fit)
  blocks <- split(seq_along(cid), cid)
  per <- min(min(lengths(blocks)), 450L %/% length(blocks))
  stopifnot(length(blocks) == cfg$n_chains, per > 0L)
  take <- unlist(lapply(blocks, function(ii)
    ii[round(seq(1, length(ii), length.out = per))]), use.names = FALSE)
  draws <- bdynets:::.gls_general_draw_fields(fit, take,
    c("B", "L", "beta_path", "theta_average", "amplitude", "alpha", "gamma",
      if (!is.null(cfg$nb_size_prior)) "nb_size"))

  # The package constructs the configured DSS path. Choose a point by
  # unweighted relative squared error in the fitted lagged log contribution.
  cfg$dss_max_draws <- min(120L, cfg$dss_max_draws, length(cid))
  path <- bdynets:::run_general_dss(fit, d$X, d$Q, d$X, d$Q, d$Y,
                                    integer(), 0, cfg, path_only = TRUE)
  D <- path$multipliers
  evaluate <- unique(round(seq(1, length(take), length.out = min(40L, length(take)))))
  by_chain <- split(evaluate, cid[take[evaluate]])
  stopifnot(identical(names(by_chain), names(blocks)))
  loss <- weighted_loss <- matrix(0, length(by_chain), ncol(D))
  energy <- weighted_energy <- numeric(length(by_chain))
  for (a in unique(pairs$target)) {
    ii <- which(pairs$target == a)
    X <- d$X[, pairs$predictor[ii], drop = FALSE]
    omitted <- 1 - D[ii, , drop = FALSE]
    # Accumulate the Gram matrices by chain before evaluating every support.
    # Weights use the unprojected vanilla mean, with the package DSS bounds.
    for (i in seq_along(by_chain)) {
      G <- Gw <- matrix(0, length(ii), length(ii))
      for (j in by_chain[[i]]) {
        beta <- matrix(draws$beta_path[j, , ], nrow = nrow(X))
        loading <- matrix(draws$L[j, ii, ], nrow = length(ii))
        U <- sweep(tcrossprod(beta, loading), 2L, draws$B[j, ii], "+") * X
        ynet <- rowSums(U)
        eta <- draws$alpha[j, a] + drop(d$Q %*% draws$gamma[j, a, ]) + ynet
        w <- bdynets:::.gls_dss_weights(eta, cfg$dss_weight, draws$nb_size[j])
        energy[i] <- energy[i] + sum(ynet^2)
        weighted_energy[i] <- weighted_energy[i] + sum(w * ynet^2)
        G <- G + crossprod(U)
        Gw <- Gw + crossprod(U * sqrt(w))
      }
      loss[i, ] <- loss[i, ] + colSums(omitted * (G %*% omitted))
      weighted_loss[i, ] <- weighted_loss[i, ] + colSums(omitted * (Gw %*% omitted))
    }
  }
  tab <- path$path
  # Count distinct directed pairs, collapsing over the six lags. Cross pairs
  # exclude own histories. n_selected still counts individual lag terms.
  group <- paste(pairs$target, pairs$source)
  active <- rowsum(1L * (D > cfg$dss_zero_tolerance), group, reorder = FALSE) > 0
  cross <- (pairs$target != pairs$source)[!duplicated(group)]
  tab$n_pairs <- colSums(active)
  tab$n_cross <- colSums(active[cross, , drop = FALSE])
  tab$relative_squared_error <- colSums(loss) / max(sum(energy), .Machine$double.eps)
  tab$weighted_relative_error <- colSums(weighted_loss) / max(sum(weighted_energy), .Machine$double.eps)
  eligible <- which(tab$relative_squared_error <= .05)
  stopifnot(all(is.finite(tab$relative_squared_error)), length(eligible) > 0L,
            all(is.finite(tab$weighted_relative_error)),
            any(tab$candidate_type == "continuous full" & tab$relative_squared_error == 0 &
                tab$weighted_relative_error == 0 & tab$n_pairs == 106L & tab$n_cross == 82L))
  best <- eligible[which.min(tab$n_selected[eligible])]
  tab$chosen <- seq_len(ncol(D)) == best
  tab$path_draws <- cfg$dss_max_draws
  tab$summary_draws <- length(take)
  tab$evaluation_draws <- length(evaluate)
  # Each chain evaluates the same pooled solution. Pool losses and energies
  # separately above because chain-specific denominators differ.
  chain <- data.frame(chain = as.integer(names(by_chain)),
    evaluation_draws = unname(lengths(by_chain)), n_selected = tab$n_selected[best],
    n_pairs = tab$n_pairs[best], n_cross = tab$n_cross[best],
    relative_squared_error = loss[, best] / pmax(energy, .Machine$double.eps),
    weighted_relative_error = weighted_loss[, best] / pmax(weighted_energy, .Machine$double.eps))

  ids <- colnames(d$Y)
  limits <- apply(draws$theta_average, 2L, quantile, probs = c(.025, .975), names = FALSE)
  terms <- data.frame(source = ids[pairs$source], target = ids[pairs$target],
    lag = pairs$lag, lag_hours = 3L * pairs$lag,
    mean_theta = colMeans(draws$theta_average), lower = limits[1L, ], upper = limits[2L, ],
    rms_theta = colMeans(draws$amplitude), prob_positive_average = colMeans(draws$theta_average > 0),
    multiplier = D[, best], retained = D[, best] > cfg$dss_zero_tolerance)
  support <- aggregate(cbind(candidate = rep(1L, nrow(pairs)), retained = as.integer(terms$retained)),
                       list(lag = terms$lag), sum)
  support$lag_hours <- 3L * support$lag
  stopifnot(nrow(terms) == 636L, nrow(support) == 6L, all(support$candidate == 106L),
            sum(support$retained) == tab$n_selected[best])
  list(dss_path = tab, dss_terms = terms, dss_support = support, dss_chain = chain)
}
