# Standalone Poisson benchmarks. Only package dependencies are stats and parallel.
# Fixed coefficients are fitted on all processed training observations, exactly
# as for GLS. Quality determines which inner validation errors are scored.
# The caller masks the final forecasts. No final outcomes are used here.

.count_validate <- function(d, method, profile, cores) {
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !(method %in% c("baseline-pool", "own-pool", "pnar", "ridge", "lasso") ||
        grepl("^pnar[1-6]-(pool|site)$", method))) stop("Unknown count method")
  if (length(profile) != 1L || !profile %in% c("smoke", "pilot", "full"))
    stop("Unknown count profile")
  if (length(cores) != 1L || !is.numeric(cores) || !is.finite(cores) || cores < 1 || cores != floor(cores))
    stop("cores must be a positive integer")
  if (length(d$app) != 1L || !d$app %in% c("divvy", "pems", "chicago"))
    stop("Expected d$app to be divvy, pems or chicago")
  y <- d$Y
  n <- nrow(y)
  k <- ncol(y)
  if (!is.matrix(y) || !is.numeric(y) || k < 1L ||
      !is.logical(d$quality) || !identical(dim(d$quality), dim(y)) || anyNA(d$quality))
    stop("Expected Y and a logical quality matrix of the same size")
  tr <- d$tr
  te <- d$te
  rows <- c(tr, te)
  if (length(tr) < 2L || !length(te) || !is.numeric(rows) ||
      any(!is.finite(rows)) || any(rows != floor(rows)) || min(rows) < 1L ||
      max(rows) > n || any(diff(rows) <= 0L) || any(diff(tr) != 1L))
    stop("Expected consecutive training rows followed by ordered test rows")
  obs <- y[tr, , drop = FALSE]
  if (any(!is.finite(obs)) || any(obs < 0 | obs != floor(obs)))
    stop("Training Y must contain processed, nonnegative counts")
  if (!is.matrix(d$Q) || nrow(d$Q) != n || any(!is.finite(d$Q)))
    stop("Invalid calendar matrix Q")
  if (!is.null(d$history) &&
      (!identical(dim(d$history), dim(y)) || any(!is.finite(d$history))))
    stop("Invalid history matrix")
  labels <- names(d$lag_counts)
  offsets <- suppressWarnings(as.integer(labels))
  if (!length(offsets) || length(offsets) > 6L || anyNA(offsets) ||
      any(offsets < 1L) || any(diff(offsets) <= 0L))
    stop("Supply 1 to 6 increasing labeled lag offsets")
  for (x in d$lag_counts) {
    if (!is.matrix(x) || !is.numeric(x) || !identical(dim(x), dim(y)) ||
        (!is.null(colnames(x)) && !identical(colnames(x), colnames(y))) ||
        any(!is.finite(x)) || any(x < 0))
      stop("Invalid aligned matrix in lag_counts")
  }
  w <- d$graph$W
  if (!is.matrix(w) || !identical(dim(w), c(k, k)) || any(!is.finite(w)) ||
      any(w < 0) || any(diag(w) != 0) ||
      any(rowSums(w) != 0 & abs(rowSums(w) - 1) > 1e-9))
    stop("W must have zero diagonal and normalized or empty rows")
  if (method %in% c("ridge", "lasso")) {
    pairs <- d$pairs
    cols <- c("target", "source", "lag")
    if (!is.data.frame(pairs) || !all(cols %in% names(pairs)) ||
        anyDuplicated(pairs[cols]) || any(!pairs$lag %in% offsets) ||
        any(!pairs$source %in% seq_len(k)) || any(!pairs$target %in% seq_len(k)) ||
        any(tabulate(pairs$target, nbins = k) == 0))
      stop("Invalid source-target-lag dictionary")
  }
  offsets
}

# Use the same centering, sample SD and constant-column rule as GLS, per
# source and offset. Center history on the fitting prefix during tuning.
.count_inputs <- function(d, train, offsets, explicit = FALSE) {
  # Preserve fractional imputed PeMS prehistory without rounding.
  x <- do.call(cbind, lapply(unname(d$lag_counts), log1p))
  z <- x[train, , drop = FALSE]
  s <- apply(z, 2L, stats::sd)
  x <- sweep(sweep(x, 2L, colMeans(z)), 2L, ifelse(s < 1e-8, 1, s), "/")
  x[, s == 0] <- 0
  history <- d$history
  if (!is.null(history) && !identical(train, d$tr))
    history <- history - mean(history[train, , drop = FALSE])
  k <- ncol(d$Y)
  calendar <- function(j) cbind(1, d$Q, if (!is.null(history)) history[, j])
  base <- lapply(seq_len(k), calendar)
  if (explicit) {
    p <- d$pairs
    ix <- p$source + k * (match(p$lag, offsets) - 1L)
    return(lapply(seq_len(k), function(j)
      cbind(base[[j]], x[, ix[p$target == j], drop = FALSE])))
  }
  # Columns are interleaved own, neighbor, own, neighbor, ... .
  network <- matrix(0, nrow(x), ncol(x))
  for (i in seq_along(offsets)) {
    at <- seq_len(k) + k * (i - 1L)
    network[, at] <- x[, at, drop = FALSE] %*% t(d$graph$W)
  }
  terms <- lapply(seq_len(k), function(j) {
    at <- j + k * (seq_along(offsets) - 1L)
    cbind(x[, at, drop = FALSE], network[, at, drop = FALSE])[,
      c(rbind(seq_along(offsets), length(offsets) + seq_along(offsets))), drop = FALSE]
  })
  list(base = base, terms = terms)
}

# No random numbers are drawn. Only independent site fits can run in parallel.
.count_sites <- function(k, cores, fun) {
  task <- function(j) {
    tryCatch(fun(j), error = function(e) list(error = sprintf("site %d: %s", j, conditionMessage(e))))
  }
  workers <- min(cores, k)
  values <- if (workers > 1L && .Platform$OS.type == "unix")
    parallel::mclapply(seq_len(k), task, mc.cores = workers, mc.set.seed = FALSE,
                       mc.allow.recursive = FALSE) else lapply(seq_len(k), task)
  failures <- vapply(values, function(z)
    if (!is.list(z)) "worker failed" else if (!is.null(z$error)) z$error else "", "")
  if (any(nzchar(failures))) {
    errors <- failures[nzchar(failures)]
    stop(sprintf("%d of %d fits failed. %s", length(errors), k, errors[1L]), call. = FALSE)
  }
  values
}

.count_irls <- function(x, y) {
  messages <- character()
  fit <- withCallingHandlers(
    stats::glm.fit(x, y, family = stats::poisson(), control = stats::glm.control(maxit = 200L)),
    warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  if (!isTRUE(fit$converged)) stop("Poisson IRLS did not converge")
  if (!any(y > 0)) messages <- c(messages, "All training counts zero, intercept at boundary")
  if (isTRUE(fit$boundary) || any(fit$fitted.values < 10 * .Machine$double.eps))
    messages <- c(messages, "Poisson IRLS reached a numerical boundary or a numerically zero rate")
  b <- fit$coefficients
  b[is.na(b)] <- 0  # Aliased columns, including empty W rows.
  if (any(!is.finite(b))) stop("Nonfinite Poisson coefficients")
  list(b = b, warnings = unique(messages), aliased = ncol(x) - fit$rank)
}

.count_unpenalized <- function(d, input, train, eval, offsets, method, cores) {
  k <- ncol(d$Y)
  own <- method == "own-pool"
  order <- if (own) length(offsets) else if (method == "baseline-pool") 0L else
    as.integer(substr(method, 5L, 5L))
  if (order > length(offsets))
    stop(sprintf("%s requests %d offsets, only %d are admitted", method, order, length(offsets)))
  at <- if (own) 2L * seq_len(order) - 1L else seq_len(2L * order)
  X <- lapply(seq_len(k), function(j)
    cbind(input$base[[j]], input$terms[[j]][, at, drop = FALSE]))
  pooled <- endsWith(method, "-pool")
  if (pooled) {
    x <- do.call(rbind, lapply(X, function(x) x[train, , drop = FALSE]))
    fit <- .count_irls(x, c(d$Y[train, , drop = FALSE]))
  }
  predict_site <- function(j) {
    res <- if (pooled) fit else .count_irls(X[[j]][train, , drop = FALSE], d$Y[train, j])
    mu <- exp(drop(X[[j]][eval, , drop = FALSE] %*% res$b))
    if (any(!is.finite(mu))) stop("Poisson rate overflowed")
    if (any(mu == 0)) res$warnings <- c(res$warnings, "Predicted rate underflowed")
    # A diagnostic only. Never alter or discard a finite forecast on this basis.
    if (max(mu) > 1e3 * max(1, d$Y[train, j]))
      res$warnings <- c(res$warnings, "Prediction exceeds 1000 times the site training maximum (floor 1)")
    list(mu = mu, warnings = res$warnings, aliased = res$aliased)
  }
  parts <- .count_sites(k, if (pooled) 1L else cores, predict_site)
  mu <- do.call(cbind, lapply(parts, "[[", "mu"))
  list(mu = mu, metadata = list(selected = method, offsets = offsets[seq_len(order)],
    pooling = if (pooled) "pooled" else "site", max_mu = max(mu),
    converged = TRUE, unstable = any(vapply(parts, function(z) length(z$warnings) > 0L, TRUE)),
    warnings = unique(unlist(lapply(parts, "[[", "warnings"))),
    aliased = if (pooled) fit$aliased else sum(vapply(parts, "[[", 0, "aliased"))))
}

# The intercept is free. Penalize every other slope, including the calendar.
# Each site's mean loss is divided by max(1, mean training count). Split
# positive and negative parts for exact L1 optimization with box constraints.
.count_penalty_path <- function(X, y, train, eval, grid, method, refine = FALSE) {
  m <- X[train, , drop = FALSE]
  v <- y[train]
  if (!any(v > 0)) return(list(mu = matrix(0, length(eval), length(grid)),
                           kkt = numeric(length(grid)), zero = TRUE))
  lasso <- method == "lasso"
  design <- if (lasso) cbind(m, -m[, -1L, drop = FALSE]) else m
  p <- ncol(m)
  scale <- length(v) * max(mean(v), 1)
  b <- c(log(mean(v)), rep(0, ncol(design) - 1L))
  lo <- if (lasso) c(-Inf, rep(0, length(b) - 1L)) else rep(-Inf, length(b))
  mu <- matrix(0, length(eval), length(grid))
  kkt <- numeric(length(grid))
  for (i in seq_along(grid)) {
    lam <- grid[i]
    pen <- c(0, rep(lam, length(b) - 1L))
    fn <- function(x) {
      eta <- drop(design %*% x)
      sum(exp(eta) - v * eta) / scale + if (lasso) sum(pen * x) else sum(pen * x^2) / 2
    }
    gr <- function(x) {
      r <- exp(drop(design %*% x)) - v
      drop(crossprod(design, r)) / scale + if (lasso) pen else pen * x
    }
    opt <- stats::optim(b, fn, gr, method = "L-BFGS-B", lower = lo,
      control = list(factr = 1e2, maxit = 3000L, pgtol = 1e-8, lmm = 15L))
    if (refine) {
      # Same objective, grid and validation rule. As in the 2017 check,
      # continue the optimizer at every penalty on the affected path.
      initial_cost <- fn(opt$par)
      opt <- stats::optim(opt$par, fn, gr, method = "L-BFGS-B", lower = lo,
        control = list(factr = 1, maxit = 3000L, pgtol = 1e-10, lmm = 15L))
      if (!isTRUE(fn(opt$par) <= initial_cost + 1e-10))
        stop("Numerical recovery raised the objective.")
    }
    b <- opt$par
    beta <- if (lasso) c(b[1L], b[2:p] - b[p + seq_len(p - 1L)]) else b
    score <- drop(crossprod(m, exp(m %*% beta) - v)) / scale
    sg <- score[-1L]
    slope <- beta[-1L]
    err <- if (lasso) ifelse(abs(slope) < 1e-8, pmax(0, abs(sg) - lam),
                             abs(sg + lam * sign(slope))) else abs(sg + lam * slope)
    kkt[i] <- max(abs(score[1L]), err)
    if (lasso && !refine && is.finite(kkt[i]) && kkt[i] > 1e-4) {
      retry <- .count_penalty_path(X, y, train, eval, grid, method, refine = TRUE)
      retry$recovery <- data.frame(penalty = lam, initial_kkt = kkt[i],
                                   initial_code = opt$convergence, final_kkt = retry$kkt[i])
      return(retry)
    }
    if (!is.finite(kkt[i]) || kkt[i] > 1e-4)
      stop(sprintf("KKT error %g at penalty %g, optimizer code %d", kkt[i], lam, opt$convergence))
    mu[, i] <- exp(X[eval, , drop = FALSE] %*% beta)
    if (any(!is.finite(mu[, i])) || any(mu[, i] == 0))
      stop(sprintf("Numerical failure forecasting at penalty %g", lam))
  }
  list(mu = mu, kkt = kkt, zero = FALSE)
}

.count_penalized <- function(d, method, profile, offsets, inner, val, valid, cores) {
  grid <- 10^seq(0, -4, length.out = if (profile == "smoke") 3L else 13L)
  path <- function(tr, ev, lambda) {
    X <- .count_inputs(d, tr, offsets, explicit = TRUE)
    .count_sites(ncol(d$Y), cores, function(j)
      .count_penalty_path(X[[j]], d$Y[, j], tr, ev, lambda, method))
  }
  tuning <- path(inner, val, grid)
  loss <- vapply(seq_along(grid), function(i) {
    mu <- do.call(cbind, lapply(tuning, function(z) z$mu[, i]))
    mean(abs(d$Y[val, , drop = FALSE][valid] - mu[valid]))
  }, 0)
  if (!any(is.finite(loss))) stop("No finite inner validation losses")
  best <- which.min(loss)
  final <- path(d$tr, d$te, grid[best])
  mu <- do.call(cbind, lapply(final, "[[", "mu"))
  recoveries <- function(fits, stage) {
    do.call(rbind, lapply(seq_along(fits), function(j) {
      rec <- fits[[j]]$recovery
      if (!is.null(rec)) data.frame(stage = stage, site = j, rec)
    }))
  }
  list(mu = mu, metadata = list(selected = method, offsets = offsets,
    converged = TRUE, unstable = FALSE, max_mu = max(mu),
    penalty = grid[best], max_kkt = max(unlist(lapply(c(tuning, final), "[[", "kkt"))),
    kkt_recovery = rbind(recoveries(tuning, "validation"), recoveries(final, "final")),
    zero_sites_inner = sum(vapply(tuning, "[[", TRUE, "zero")),
    zero_sites_final = sum(vapply(final, "[[", TRUE, "zero")),
    tuning = data.frame(penalty = grid, mae = loss, selected = seq_along(grid) == best)))
}

run_count <- function(d, method, profile, seed, cores) {
  offsets <- .count_validate(d, method, profile, cores)
  tuned <- method %in% c("pnar", "ridge", "lasso")
  if (tuned) {
    size <- switch(d$app, divvy = length(d$validation), pems = 192L, chicago = 8L)
    if (size < 1L || length(d$tr) < size + 2L) stop("Insufficient rows for the inner validation block")
    val <- d$tr[length(d$tr) + seq_len(size) - size]
    if (d$app == "divvy") stopifnot(identical(val, d$validation))
    inner <- d$tr[seq_len(length(d$tr) - size)]
    valid <- d$quality[val, , drop = FALSE]
    if (!any(valid)) stop("Inner validation has no quality-approved cells")
  }
  if (method %in% c("ridge", "lasso")) {
    ans <- .count_penalized(d, method, profile, offsets, inner, val, valid, cores)
  } else {
    selected <- method
    if (method == "pnar") {
      z <- .count_inputs(d, inner, offsets)
      tag <- paste0("pnar", seq_along(offsets))
      candidates <- c(paste0(tag, "-pool"), paste0(tag, "-site"))
      tuning <- do.call(rbind, lapply(candidates, function(m) {
        tryCatch({
          res <- .count_unpenalized(d, z, inner, val, offsets, m, cores)
          loss <- mean(abs(d$Y[val, , drop = FALSE][valid] - res$mu[valid]))
          if (!is.finite(loss)) stop("Nonfinite validation MAE")
          data.frame(method = m, mae = loss, error = "", unstable = res$metadata$unstable,
                     warnings = paste(res$metadata$warnings, collapse = " / "))
        }, error = function(e)
          data.frame(method = m, mae = Inf, error = conditionMessage(e), unstable = TRUE, warnings = ""))
      }))
      if (!any(is.finite(tuning$mae)))
        stop(sprintf("No PNAR candidate succeeded. First failure was %s", tuning$error[1L]))
      best <- which.min(tuning$mae)
      tuning$selected <- seq_along(candidates) == best
      selected <- candidates[best]
    }
    z <- .count_inputs(d, d$tr, offsets)
    ans <- .count_unpenalized(d, z, d$tr, d$te, offsets, selected, cores)
    if (method == "pnar") ans$metadata$tuning <- tuning
  }
  if (tuned) {
    ans$metadata$validation_rows <- range(val)
    ans$metadata$validation_n <- sum(valid)
  }
  ans$metadata$method <- method
  ans$metadata$profile <- profile
  ans$metadata$deterministic <- TRUE
  stopifnot(identical(dim(ans$mu), c(length(d$te), ncol(d$Y))),
            all(is.finite(ans$mu)), all(ans$mu >= 0))
  dimnames(ans$mu) <- list(if (!is.null(d$time)) as.character(d$time[d$te]), colnames(d$Y))
  ans
}
