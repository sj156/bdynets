# Retrospective inference for the 24-route panel. At a fixed posterior draw,
# averaging B + L beta(t) over slots is equivalent to using the period mean
# of beta. Pair contrasts are formed before pooling draws or computing limits.
annual_summary <- function(fit, pairs, times, static = FALSE) {
  months <- substr(times, 1L, 7L)
  stopifnot(length(times) == 2080L, !is.unsorted(times, strictly = TRUE),
            identical(unique(months), format(seq(as.Date("2025-11-01"),
              by = "month", length.out = 12L), "%Y-%m")),
            !anyDuplicated(pairs[c("target", "source", "lag")]),
            all(pairs$source %in% 1:24), all(pairs$target %in% 1:24))
  # Three-hour incoming effects across the whole network, plus the five
  # longer lags of all four routes feeding Desplaines -> Fairbanks.
  sel <- which(pairs$source != pairs$target &
                 (pairs$lag == 1L | pairs$target == 1L))
  p <- pairs[sel, , drop = FALSE]
  focal <- which(p$lag == 1L & p$target == 1L)
  stopifnot(sum(p$lag == 1L) == 82L, setequal(p$source[focal], c(2, 7, 12, 17)))
  slots <- c(list(annual = seq_along(times),
                  DJF = which(months %in% c("2025-12", "2026-01", "2026-02")),
                  JJA = which(months %in% c("2026-06", "2026-07", "2026-08"))),
             split(seq_along(times), months))
  chains <- fit$chains
  chain_ids <- vapply(chains, function(ch) as.integer(ch$chain_id), integer(1))
  cfg <- fit$control
  n <- floor((cfg$n_iter - cfg$burn_mcmc) / cfg$thin)
  stopifnot(n > 0, length(chains) > 0L, !anyDuplicated(chain_ids))
  if (!is.null(cfg$n_chains)) stopifnot(length(chains) == cfg$n_chains)
  N <- n * length(chains)
  B <- matrix(NA_real_, N, nrow(p))
  if (!static) {
    L <- matrix(NA_real_, N, nrow(p))
    beta <- matrix(NA_real_, N, length(slots), dimnames = list(NULL, names(slots)))
  }
  fields <- if (static) "B" else c("B", "L", "beta_path", "theta_average")
  for (i in seq_along(chains)) {
    ch <- chains[[i]]
    # Batch on chunk boundaries. The package validates indices and checksums.
    sizes <- ch$draw_chunks$sizes
    stopifnot(length(sizes) > 0L, sum(sizes) == n)
    ends <- c(0L, cumsum(sizes))
    batch <- max(1L, 500L %/% max(sizes))
    for (j in seq.int(1L, length(sizes), by = batch)) {
      ids <- seq.int(ends[j] + 1L, ends[min(j + batch, length(ends))])
      z <- bdynets:::.gls_read_disk_draws(list(ch), fit$draw_store$path, cfg, ids, fields)
      rows <- (i - 1L) * n + ids
      stopifnot(ncol(z$B) == nrow(pairs), all(is.finite(z$B)))
      B[rows, ] <- z$B[, sel, drop = FALSE]
      if (static) next
      stopifnot(identical(dim(z$L), c(dim(z$B), 1L)),
                identical(dim(z$beta_path), c(length(ids), length(times), 1L)),
                all(is.finite(z$L)), all(is.finite(z$beta_path)))
      L[rows, ] <- z$L[, sel, 1L, drop = FALSE]
      for (period in names(slots)) {
        beta[rows, period] <- rowMeans(z$beta_path[, slots[[period]], 1L, drop = FALSE])
      }
      reconstructed <- B[rows, , drop = FALSE] + L[rows, , drop = FALSE] * beta[rows, "annual"]
      stopifnot(max(abs(reconstructed - z$theta_average[, sel, drop = FALSE])) < 1e-7)
    }
  }
  coef_at <- function(k, period) {
    if (static) return(B[, k])
    B[, k] + L[, k] * beta[, period]
  }
  stats_one <- function(x) {
    q <- quantile(x, c(.025, .975), names = FALSE)
    data.frame(mean = mean(x), sd = sd(x), lower = q[1L], upper = q[2L],
               p_positive = mean(x > 0))
  }
  pooled <- function(x) {
    # Constants include any change under a static fit. Do not turn a
    # degenerate indicator or a smoke run into a passing diagnostic.
    d <- c(rhat = NA_real_, ess_bulk = NA_real_, ess_tail = NA_real_)
    capped <- FALSE
    if (n >= 8L && length(chains) >= 2L && min(x) < max(x)) {
      m <- matrix(x, nrow = n)
      d[] <- withCallingHandlers(
        c(posterior::rhat(m), posterior::ess_bulk(m), posterior::ess_tail(m)),
        warning = function(w) {
          if (startsWith(conditionMessage(w), "The ESS has been capped")) {
            capped <<- TRUE
            invokeRestart("muffleWarning")
          }
        })
    }
    cbind(stats_one(x), as.data.frame(as.list(d)), ess_capped = capped)
  }
  bind <- function(x) {
    z <- do.call(rbind, unname(x))
    rownames(z) <- NULL
    z
  }
  key <- data.frame(source = sprintf("e%02d", p$source),
                    target = sprintf("e%02d", p$target), lag_hours = 3L * p$lag)
  edges <- bind(lapply(seq_len(nrow(p)), function(k) {
    a <- pooled(coef_at(k, "annual"))
    w <- coef_at(k, "DJF")
    s <- coef_at(k, "JJA")
    cbind(key[rep(k, 4L), ],
          period = c("annual", "DJF", "JJA", "DJF_minus_JJA"),
          rbind(a, if (static) a else pooled(w), if (static) a else pooled(s), pooled(w - s)))
  }))
  monthly <- bind(lapply(focal, function(k) {
    bind(lapply(unique(months), function(m) {
      cbind(key[k, ], month = m, pooled(coef_at(k, m)))
    }))
  }))
  idx <- setNames(focal[match(c(7L, 2L, 12L, 17L), p$source[focal])],
                  c("Clark", "Fairbanks", "Wabash", "Loomis"))
  gap <- function(period, other) {
    coef_at(idx[["Clark"]], period) - coef_at(idx[[other]], period)
  }
  w <- gap("DJF", "Fairbanks")
  s <- gap("JJA", "Fairbanks")
  comparisons <- list(
    Clark_minus_Fairbanks_DJF = w,
    Clark_minus_Fairbanks_JJA = s,
    Clark_minus_Fairbanks_DJF_minus_JJA = w - s,
    # The mean of this draw-level event is the joint posterior probability.
    Clark_minus_Fairbanks_reversal = as.numeric(w > 0 & s < 0),
    Clark_minus_Wabash_annual = gap("annual", "Wabash"),
    Clark_minus_Fairbanks_annual = gap("annual", "Fairbanks"),
    Clark_minus_Loomis_annual = gap("annual", "Loomis"))
  contrasts <- bind(lapply(names(comparisons), function(nm) {
    cbind(quantity = nm, pooled(comparisons[[nm]]))
  }))
  by_chain <- bind(lapply(names(comparisons), function(nm) {
    x <- matrix(comparisons[[nm]], nrow = n)
    bind(lapply(seq_along(chains), function(i) {
      cbind(quantity = nm, chain = chain_ids[i], stats_one(x[, i]))
    }))
  }))
  list(contrasts = contrasts, by_chain = by_chain, monthly = monthly, edges = edges)
}
