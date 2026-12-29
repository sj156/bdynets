# Adaptive GLS. The working Poisson likelihood, conditional on the optional
# gamma exposures, is separate from the deterministic discount reference.
# Coefficients follow receiver-major dictionary order, with one entry per lag term.

.agls_slice <- function(x, fun, lo, hi) {
  lev <- fun(x) - rexp(1)
  stopifnot(is.finite(lev))
  for (j in 1:200) {
    a <- runif(1, lo, hi)
    if (isTRUE(fun(a) >= lev)) return(a)
    if (a < x) lo <- a else hi <- a
  }
  stop("slice failed")
}

.agls_copulaFun <- function(P) {
  idx <- which(P != 0 & lower.tri(P), arr.ind = TRUE)
  dg <- diag(P)
  i <- idx[, 1]
  j <- idx[, 2]
  v <- P[idx]
  function(tau, raw) .agls_globalKernel(tau, raw, dg, i, j, v)
}

# Slice on log q. Include the log-scale Jacobian. No truncation.
.agls_draw_q <- function(level, q, phi, relative, q0 = .10) {
  n <- length(level)
  S <- sum(((level - phi * c(0, level[-n])) / relative)^2)
  objective <- function(l) (1 - n) * l - .5 * (S * exp(-2 * l) + exp(2 * l) / q0^2)
  start <- log(q)
  w <- 2 / sqrt(n)
  threshold <- objective(start) - rexp(1)
  stopifnot(S > 0, is.finite(threshold))
  left <- start - w * runif(1)
  right <- left + w
  while (objective(left) > threshold) left <- left - w
  while (objective(right) > threshold) right <- right + w
  for (i in 1:200) {
    l <- runif(1, left, right)
    if (objective(l) >= threshold) return(exp(l))
    if (l < start) left <- l else right <- l
  }
  stop("failed scale update")
}

# Common state anchored at h_0=0 for both AR and RW.
.agls_draw_phi <- function(h, q, phi) {
  n <- length(h)
  xx <- sum((h[-n] / q[-1])^2)
  xy <- sum(h[-1] * h[-n] / q[-1]^2)
  # Quadratic conditional, uniform prior supported on (-.98,.98).
  .agls_slice(phi, function(p) (xy * p - xx * p^2 / 2), -.98, .98)
}

.agls_move_center <- function(h, center, prior, sd, M, phi, q) {
  n <- length(h)
  DX <- M
  DX[-1,] <- M[-1,] - phi * M[-n,]
  Dh <- h - phi * c(0, h[-n])
  p <- sd^-2
  J <- diag(p, length(p)) + crossprod(DX / q)
  g <- (center - prior) * p - crossprod(DX / q, Dh / q)
  L <- chol(J)
  c <- as.numeric(backsolve(L, forwardsolve(t(L), g) + rnorm(length(p))))
  list(level = h + c(M %*% c), center = center - c)
}

# Gaussian pooling. Match the previous E[var(alpha_i | scale)]=1/8.
.agls_alpha_sd <- .5 / sqrt(2)
.agls_initial_pool <- function(y, id) {
  m <- log(max(mean(y), .5 / nrow(y)))
  sig <- c(.05, .17, .35, .68)[id]
  list(prior_mean = m, prior_precision = 1 / 9, mean = m, log_global = log(sig),
       precision = matrix(sig^-2, ncol(y), 1))
}

.agls_centered_scale <- function(x, b) (1 - length(b)) * x - .5 * (sum(b * b) * exp(-2 * x) + exp(2 * x) / .agls_alpha_sd^2)
.agls_refresh_intercepts <- function(pool, alpha) {
  # A draw of the center is necessary when a supplied start is tied.
  if (all(alpha == pool$mean)) {
    H <- pool$prior_precision + sum(pool$precision)
    pool$mean <- rnorm(1, (pool$prior_mean * pool$prior_precision + sum(pool$precision * alpha)) / H, sqrt(1 / H))
  }
  b <- alpha - pool$mean
  stopifnot(sum(b * b) > 0, all(is.finite(b)))
  x <- pool$log_global
  w <- 2 / sqrt(length(b))
  height <- .agls_centered_scale(x, b) - rexp(1)
  lo <- x - w * runif(1)
  hi <- lo + w
  while (.agls_centered_scale(lo, b) > height) lo <- lo - w
  while (.agls_centered_scale(hi, b) > height) hi <- hi + w
  for (i in seq_len(200)) {
    z <- runif(1, lo, hi)
    if (.agls_centered_scale(z, b) >= height) break
    if (z < x) lo <- z else hi <- z
  }
  if (.agls_centered_scale(z, b) < height) stop("Intercept scale slice failed.")
  pool$log_global <- z
  pool$precision[] <- exp(-2 * z)
  H <- pool$prior_precision + sum(pool$precision)
  pool$mean <- rnorm(1, (pool$prior_mean * pool$prior_precision + sum(pool$precision * alpha)) / H, sqrt(1 / H))
  pool
}

.agls_project <- function(x) x - rowMeans(x)
.agls_rms <- function(x) sqrt(mean(x^2))

# Training-only initial time contrast. The two starts use different numbers
# of windows and different scales. All entries of B and L start at zero.
.agls_start_path <- function(X, y, id) {
  n <- nrow(y)
  windows <- min(n, if (id == 1L) 5L else 7L)
  r <- sweep(y, 2, pmax(colMeans(y), .5 / n), "/") - 1
  index <- split(seq_len(n), cut(seq_len(n), windows, labels = FALSE))
  mat <- t(vapply(index, function(i) c(crossprod(X[i, , drop = FALSE], r[i, , drop = FALSE])) / length(i), numeric(ncol(X) * ncol(y))))
  u <- svd(scale(mat, scale = FALSE), nu = 1L, nv = 0L)$u[, 1]
  path <- approx(vapply(index, mean, 0.), tanh(2 * sqrt(windows) * u), xout = seq_len(n), rule = 2)$y
  if (sd(path) < 1e-12) path <- seq(-1, 1, length.out = n)
  path <- (path - mean(path)) * (if (id == 1L) 1.25 else -2) / sd(path)
  c(path[1], path)
}

# Unit half-Cauchy hyperpriors. For each pair z = B^2 + (L/c_ell)^2.
# Integrate out the inverse-gamma auxiliary between updates. The second
# move preserves all Gaussian SDs while moving the local and global scales.
.agls_scales <- function(z, lambda, tau, chi, feature, own, rate, learn) {
  counts <- c(sum(!own), sum(own))
  index <- 1L + own
  w <- exp(chi * feature)
  aux <- rexp(2L, 1 + 1 / tau^2)
  val <- z / (lambda * w)^2
  tau <- 1 / sqrt(rgamma(2L, counts + .5, rate = aux + .5 * c(sum(val[!own]), sum(val[own]))))
  if (learn) {
    val <- z / (lambda * tau[index])^2
    for (j in 1:4) {
      cand <- abs(chi + rnorm(1, sd = 1.5 / sqrt(counts[1])))
      ratio <- -(cand - chi) * (rate + 2 * sum(feature)) - .5 * sum(val * (exp(-2 * cand * feature) - exp(-2 * chi * feature)))
      if (is.finite(ratio) && ratio > -rexp(1)) chi <- cand
    }
  }
  s <- tau[index] * exp(chi * feature)
  for (j in seq_len(2L + learn)) {
    t1 <- tau
    x1 <- chi
    if (j <= 2L && counts[j] == 0L) next
    if (j <= 2L) t1[j] <- tau[j] * exp(rnorm(1, sd = 3 / sqrt(counts[j]))) else
        x1 <- abs(chi + rnorm(1, sd = 3 / sqrt(counts[1])))
    s1 <- t1[index] * exp(x1 * feature)
    l1 <- lambda * s / s1
    ratio <- sum(log(t1 / tau) + log1p(tau^2) - log1p(t1^2)) - rate * (x1 - chi) +
      sum(log(s / s1) + log1p(lambda^2) - log1p(l1^2))
    if (is.finite(ratio) && ratio > -rexp(1)) {
      s <- s1
      lambda <- l1
      tau <- t1
      chi <- x1
    }
  }
  aux <- rexp(length(lambda), 1 + 1 / lambda^2)
  lambda <- 1 / sqrt(rgamma(length(lambda), 1.5, rate = aux + .5 * z / s^2))
  list(tau = tau, chi = chi, s = s, lambda = lambda)
}

.agls_ref_path <- function(y, H, off, discount) .gls_reference(y, H, off, discount, c(0, 1), FALSE)

# Shift each source's two coefficient vectors by a receiver-common amount.
# In directions shared by every receiver, absorb the ENTIRE resulting
# predictor change in h. Thus the Poisson likelihood is constant.
# Standardized coordinates use harmonic scales to avoid near-zero variances.
.agls_location_move <- function(y, X, B, L, h, H, off, sd, ce, beta, phi, q, discount, ref, reference = .agls_ref_path) {
  n <- nrow(X)
  k <- ncol(X)
  z <- sd^-2
  r <- rep(1 / sqrt(rowSums(z)), 2)
  D <- cbind(X, X * (ce * beta[-1]))
  innovations <- function(x) x - phi * rbind(0, x[-n, , drop = FALSE])
  G <- sweep(innovations(D), 2, r / q, "*")
  b <- c(crossprod(G, innovations(matrix(h)) / q)) - r * c(rowSums(B * z), rowSums(L * z) / ce)
  R <- chol(diag(2 * k) + crossprod(G))
  step <- r * backsolve(R, forwardsolve(t(R), b) + rnorm(2 * k))
  B1 <- B + step[seq_len(k)]
  L1 <- L + ce * step[k + seq_len(k)]
  off1 <- off + c(X %*% step[seq_len(k)])
  H1 <- H + c(X %*% (step[k + seq_len(k)] * ce))
  h1 <- h - c(D %*% step)
  stopifnot(max(abs((off1 - off) + (H1 - H) * beta[-1] + (h1 - h))) < 1e-9)
  r1 <- reference(y, H1, off1, discount)
  lr <- .agls_log_W(beta, r1$W) - .agls_log_W(beta, ref$W)
  if (is.finite(lr) && lr > -rexp(1)) list(B = B1, L = L1, H = H1, off = off1, h = h1, ref = r1, acc = 1)
  else list(B = B, L = L, H = H, off = off, h = h, ref = ref, acc = 0)
}

# Ancillary AR parameter moves conditional on innovations h_t-phi*h_{t-1}
# divided by q. The Jacobian cancels q^{-n}. Use full prior-CDF brackets.
.agls_ancillary <- function(h, phi, q, y, rest, q0 = .1, learn_phi = TRUE) {
  eps <- (h - phi * c(0, head(h, -1))) / q
  total <- rowSums(y)
  rate <- rowSums(exp(rest))
  ll <- function(v) sum(total * v - rate * exp(v))
  path <- function(x) as.numeric(stats::filter(eps, x, method = "recursive"))
  if (learn_phi) phi <- .agls_slice(phi, function(v) ll(q * path(v)), -.98, .98)
  unit <- path(phi)
  # Parameterize by prior probability. In the far upper tail switch
  # orientation to keep the current point away from a rounded endpoint.
  x <- pnorm(q / q0)
  if (x < 1 - 1e-10) {
    q <- q0 * qnorm(.agls_slice(x, function(p) ll(q0 * qnorm(p) * unit), .5, 1))
  } else {
    # The reflection has the same transition law as the original bracket.
    x <- pnorm(q / q0, lower.tail = FALSE)
    value <- function(p) q0 * qnorm(p, lower.tail = FALSE)
    objective <- function(p) if (p == x) ll(q * unit) else ll(value(p) * unit)
    q <- if (x < exp(-90)) .agls_tail_move(q, q0, ll, unit) else value(.agls_slice(x, objective, 0, .5))
  }
  list(h = q * unit, phi = phi, q = q)
}

# The snapshot is taken only after a full transition. Derived constants,
# including the graph precision, are reconstructed from the run manifest.
.agls_state_names <- c("pool", "alpha", "q", "qt", "phi", "global", "z", "amp",
  "rho", "f", "h", "A", "logar", "chi", "tau", "lambda", "B", "L", "beta", "index",
  "off", "H", "ref", "gamma", "calendar", "log_size", "history_slope")

.agls_chain <- function(d, cfg, chain_id, store = NULL) {
  y <- d$Y
  matched <- !is.null(cfg$matched)
  random <- identical(cfg$matched, "RE-GLS")
  allocation <- identical(cfg$likelihood, "split")
  reference <- if (allocation) .agls_allocation_reference else .agls_ref_path
  n <- nrow(y)
  k <- ncol(y)
  X <- d$X
  Q <- d$covariates
  layout <- d$layout
  m <- layout$m
  history <- d$history
  basis <- .agls_history_basis(history, Q, cfg$expanded)
  # Neither matched model shifts its history residual into a persistent state.
  if (matched && !is.null(basis)) {
    basis$h[] <- 0
    basis$design <- matrix(basis$residual, ncol = 1L)
  }
  history_slope <- 0
  product <- function(b) .agls_product(X, b, layout)
  pack <- function(b, l) {
    z <- numeric(2L * m)
    z[layout$static] <- b
    z[layout$dynamic] <- l
    z
  }
  prepend <- function(a, b, pos) {
    z <- numeric(k + length(b))
    z[pos] <- a
    z[-pos] <- b
    z
  }
  p <- ncol(Q)
  joint <- cfg$expanded && p > 0L
  if (joint) pos_joint <- .agls_joint_layout(layout, p)
  grid <- cfg$discount_grid
  ce <- cfg$dynamic_loading_scale
  id <- c(1L, 3L, 2L, 4L)[(chain_id - 1L) %% 4L + 1L]
  seed <- cfg$seed + 10L + id + 4L * ((chain_id - 1L) %/% 4L)
  set.seed(seed)
  rate <- d$rate
  cap <- .65
  t0 <- .15
  precision <- d$precision
  gamma <- matrix(0, p, k)
  calendar <- if (p) Q %*% gamma else 0
  log_size <- tail_counts <- NULL
  if (!is.null(cfg$nb_size_prior)) {
    log_size <- .gls_initial_log_size(cfg$nb_size_prior, chain_id)
    tail_counts <- .gls_nb_tail(y)
  }
  pool <- .agls_initial_pool(y, id)
  alpha <- log(pmax(.5 / n, colMeans(y)))
  if (cfg$expanded && (p || !is.null(history))) {
    init <- .agls_baseline_start(y, Q, history)
    alpha <- init$alpha
    gamma <- init$gamma
    history_slope <- init$slope
    calendar <- Q %*% gamma
    if (!is.null(history)) calendar <- calendar + history_slope * history
    pool$mean <- mean(alpha)
    if (p) pool$calendar_variance <- .0625 + apply(gamma, 1, var)
  }
  f <- dyn <- matrix(0, n, k)
  h <- numeric(n)
  state_names <- .agls_state_names
  if (matched) {
    # h and f are standardized innovations. Only the observation layer
    # sees the lognormal mean correction. The discount filter sees neither.
    sigma0 <- log(2) / qnorm(.975)
    sigma <- if (random) c(.09, .18, .32, .5)[id] else 0
    omega <- if (random) c(.2, .4, .6, .8)[id] else 0
    log_re <- function() {
      if (!random) return(dyn)
      sigma * (sqrt(omega) * h + sqrt(1 - omega) * f) - .5 * sigma^2
    }
    phi <- 0
    q <- 1 # history move has zero loading on the common process
    state_names <- c(setdiff(state_names, c("q","qt","phi","global","z","amp","rho","A","logar")),
                     "sigma", "omega")
  } else {
    gh <- .agls_copulaFun(precision)
    q <- c(.025, .075, .15, .3)[id]
    qt <- rep(q, n)
    phi <- c(-.2, .2, .6, .9)[id]
    if (!is.null(cfg$level_ar)) phi <- cfg$level_ar
    global <- c(.02, .1, .32, .50)[id]
    z <- numeric(k)
    amp <- rep(cap * global / sqrt(cap^2 + global^2), k)
    rho <- c(-.25, .1, .45, .75)[id]
    if (!is.null(cfg$graph_ar)) rho <- cfg$graph_ar
    A <- matrix(amp, n, k, byrow = TRUE)
    logar <- log(.035)
  }
  feature <- d$feature
  own <- d$own
  learn <- any(feature != 0)
  stopifnot(all(feature[own] == 0), abs(sum(feature)) < 1e-8,
            !learn || abs(mean(feature[!own]^2) - 1) < 1e-8, rate > 0)
  chi <- if (learn) c(.03, .1, .22, .3)[id] else 0
  tau <- rep(.01 * c(.5, 1, 3, 8)[id], 2)
  lambda <- abs(rcauchy(m))
  B <- L <- numeric(m)
  member <- layout$member
  beta <- .agls_start_path(X, y, id)
  index <- if (id == 1L) 1L else which.min(abs(grid - .98))
  off <- sweep(product(B), 2, alpha, "+") + calendar
  H <- product(L)
  ref <- reference(y, H, off, grid[index])

  N <- cfg$n_iter
  burn <- cfg$burn_mcmc
  keep <- (N - burn) %/% cfg$thin
  buffer <- .gls_draw_buffer(store, chain_id, keep)
  saved <- vector("list", buffer$capacity)
  first <- 1L
  pos <- 0L
  start <- proc.time()[3]
  if (!is.null(store)) {
    directory <- file.path(store$checkpoint_dir, buffer$chain)
    if (!dir.exists(directory)) dir.create(directory)
    previous <- .gls_restore_chain(directory, store, chain_id)
    if (!is.null(previous)) {
      buffer[names(previous$index)] <- previous$index
      first <- previous$iteration + 1L
      list2env(previous$state, envir = environment())
      assign(".Random.seed", previous$rng, envir = .GlobalEnv)
    }
  }
  if (first <= N) for (it in seq.int(first, N)) {
    # Temporary initialization constraint only. All retained sweeps update
    # both the common and contrast directions of the loading matrix.
    if (it <= cfg$center_sweeps && layout$dense) {
      L <- L - rowMeans(matrix(L, nrow = k))
      H <- product(L)
      ref <- reference(y, H, off, grid[index])
    }
    # The size update integrates out the preceding gamma exposures. Draw
    # fresh exposures given this size before any Poisson transitions.
    exposure <- 0
    if (allocation) {
      # With the Gamma exposure marginalized, every common logit shift
      # cancels in both the allocation and the contrast reference. Draw
      # the shared prior locations at fixed receiver deviations.
      if (it > 1L) {
        delta <- rnorm(1L, pool$prior_mean, 3) - pool$mean
        pool$mean <- pool$mean + delta
        alpha <- alpha + delta
        off <- off + delta
        if (p) {
          delta <- rnorm(p) - pool$calendar_mean
          pool$calendar_mean <- pool$calendar_mean + delta
          gamma <- gamma + delta
          change <- c(Q %*% delta)
          off <- off + change
          calendar <- calendar + change
        }
      }
      # A fresh nuisance shift has its independent prior given the logits:
      # it cancels in the multinomial. Discard the old auxiliary before
      # redrawing h, then condition all Poisson moves on the new exposure.
      q <- .15
      qt <- rep(q, n)
      h <- rnorm(n, sd = q)
      exposure <- .agls_allocation_exposure(y, off + H * beta[-1] + h + .agls_project(A * f))
    }
    if (!is.null(log_size)) {
      mu <- if (matched) exp(off + H * beta[-1] + log_re()) else
        exp(off + H * beta[-1] + h + .agls_project(A * f))
      log_size <- .gls_log_size_step(log_size, c(y), c(mu), cfg$nb_size_prior,
                                    width = .2, tail_counts = tail_counts)
      size <- exp(log_size)
      # For shape < 1 work in log space via Gamma(a+1) * U^(1/a).
      a <- c(y) + size
      small <- a < 1
      le <- log(rgamma(length(a), a + small)) - log(c(mu) + size)
      le[small] <- le[small] - rexp(sum(small)) / a[small]
      exposure <- matrix(le, n, k)
    }
    fixed <- off + H * beta[-1] + exposure
    if (matched) {
      if (random) {
        re <- .agls_matched_effects(y, fixed, h, f, precision, sigma, omega, sigma0)
        h <- re$h
        f <- re$f
        sigma <- re$sigma
        omega <- re$omega
      }
      field <- log_re() + exposure
    } else {
      h <- .agls_levelUpdate(h, fixed + .agls_project(A * f), y, qt, Inf, 2L, phi)
      adj <- h - rowMeans(A * f)
      dpart <- sweep(f, 2, amp, "*")
      m0 <- .agls_siteScales(dpart, fixed + adj + dyn * f, y, amp, z, global, cap, Inf,
                       precision, sample.int(k), h, phi, qt)
      amp <- m0$amp
      raw <- m0$raw
      A <- sweep(dyn, 2, amp, "+")
      h <- adj + rowMeans(A * f)
      if (it == 1) stopifnot(max(abs(m0$f - sweep(f, 2, amp, "*"))) < 1e-8)
      # Interweave fixed raw products, then fixed Gaussian scores.
      global <- t0 * tan(.agls_slice(atan(global / t0), function(u) gh(t0 * tan(u), raw)$ll, 0, pi / 2))
      z <- gh(global, raw)$z
      loc <- raw / global
      prop <- function(s) cap / sqrt(1 + (cap / (s * loc))^2)
      ampLL <- function(u) {
        e <- fixed + h + .agls_project(sweep(dyn, 2, prop(t0 * tan(u)), "+") * f)
        sum(y * e - exp(e))
      }
      global <- t0 * tan(.agls_slice(atan(global / t0), ampLL, 0, pi / 2))
      amp <- prop(global)
      A <- sweep(dyn, 2, amp, "+")
      # Refresh the unobserved raw mean direction and the scale at fixed field.
      # This keeps the actual additive graph disturbance exactly unchanged.
      oldfield <- .agls_project(A * f)
      f <- .agls_nullRefresh(f, precision, amp, rho, rnorm(n))
      mw <- .agls_centeredField(f, precision, amp, rho, z, global, cap, sample.int(k), numeric())
      amp <- mw$d
      z <- mw$score
      f <- .agls_nullRefresh(mw$f, precision, amp, rho, rnorm(n))
      A <- matrix(amp, n, k, byrow = TRUE)
      stopifnot(max(abs(oldfield - .agls_project(A * f))) < 1e-8)
      # The local scale now transports the full site trajectory. The common
      # state moves by exactly the change in the mean raw graph component.
      adj <- h - rowMeans(A * f)
      pt <- .agls_pathScale(f, precision, amp, rho, z, global, cap, h, phi, qt, fixed + adj, y, sample.int(k), numeric())
      amp <- pt$d
      z <- pt$score
      f <- pt$f
      h <- pt$h
      A <- matrix(amp, n, k, byrow = TRUE)
      stopifnot(max(abs(adj - h + rowMeans(A * f))) < 1e-8)
      # Persistence, then transport at fixed standardized innovations and h.
      if (is.null(cfg$graph_ar)) {
        g <- .agls_forms(f, precision)
        rho <- .agls_slice(rho, function(u) - .5 * ((n - 1) * k * log1p(-u * u) +
                (g[2] - 2 * u * g[3] + u * u * g[4]) / (1 - u * u)), -.98, .98)
        moved <- 0
        for (j in 1:3) {
          a0 <- .agls_arTransport(f, fixed + h - rowMeans(A * f), y, Inf, rho, exp(logar), A)
          f <- a0$f
          rho <- a0$rho
          moved <- moved + a0$move
        }
        if (it <= burn) logar <- min(log(.9), max(log(.0001), logar + (moved / 3 - .4) * 2 / (it + 5)^.55))
      }
      adj <- h - rowMeans(A * f)
      for (j in 1:2) {
        f <- .agls_projectedSweep(f, y, fixed + adj, precision, Inf, 1, rho, sample.int(k), h, phi, qt, A)
        h <- adj + rowMeans(A * f)
      }
      if (is.null(cfg$level_ar)) phi <- .agls_draw_phi(h, qt, phi)
      if (!allocation) q <- .agls_draw_q(h, q, phi, rep(1, n), q0 = .10)
      qt <- rep(q, n)
      field <- .agls_project(A * f) + h + exposure
    }
    pool <- .agls_refresh_intercepts(pool, alpha)
    if (cfg$expanded) {
      mv <- .agls_intercept_move(pool, alpha, history, history_slope, y,
                                  field + off + H * beta[-1L])
      if (!is.null(mv)) {
        op <- off + mv$delta
        rp <- reference(y, H, op, grid[index])
        ratio <- .agls_log_W(beta, rp$W) - .agls_log_W(beta, ref$W)
        if (is.finite(ratio) && ratio > -rexp(1)) {
          pool <- mv$pool
          alpha <- mv$alpha
          if (!is.null(history)) {
            calendar <- calendar + history * (mv$slope - history_slope)
            history_slope <- mv$slope
          }
          off <- op
          ref <- rp
        }
      }
    }
    # A shared displacement of every calendar coefficient and its prior
    # mean can be absorbed in h. All conditional deviations stay fixed.
    if (p) pool <- .gls_calendar_update(pool, t(gamma), 1)
    if (!matched) {
      shift_calendar <- cfg$expanded && p > 0
      M <- if (shift_calendar) cbind(1, Q) else matrix(1, n, 1)
      center <- c(pool$mean, if (shift_calendar) pool$calendar_mean)
      move <- .agls_move_center(h, center, c(pool$prior_mean, rep(0, ncol(M)-1L)),
                                c(3, rep(1, ncol(M)-1L)), M, phi, qt)
      delta <- move$center - center
      change <- c(M %*% delta)
      rp <- reference(y, H, off + change, grid[index])
      if (.agls_log_W(beta, rp$W) - .agls_log_W(beta, ref$W) > -rexp(1)) {
        alpha <- alpha + delta[1L]
        pool$mean <- pool$mean + delta[1L]
        if (shift_calendar) {
          pool$calendar_mean <- pool$calendar_mean + delta[-1L]
          gamma <- gamma + delta[-1L]
          calendar <- calendar + (change - delta[1L])
        }
        h <- move$level
        off <- off + change
        ref <- rp
        field <- .agls_project(A * f) + h + exposure
      }
    }
    if (!is.null(history)) {
      u <- .agls_history_move(basis, y, field + off + H * beta[-1], pool, alpha, gamma,
                              h, phi, q, history_slope)
      if (u != 0) {
        op <- off + basis$residual * u
        rp <- reference(y, H, op, grid[index])
        ratio <- .agls_log_W(beta, rp$W) - .agls_log_W(beta, ref$W)
        if (is.finite(ratio) && ratio > -rexp(1)) {
          history_slope <- history_slope + u
          pool$mean <- pool$mean - basis$center[1] * u
          alpha <- alpha - basis$C[1, ] * u
          if (p) {
            pool$calendar_mean <- pool$calendar_mean - basis$center[-1] * u
            gamma <- gamma - basis$C[-1, , drop = FALSE] * u
          }
          calendar <- Q %*% gamma + history * history_slope
          if (!matched) h <- h - basis$h * u
          if (!matched) field <- .agls_project(A * f) + h + exposure
          off <- op
          ref <- rp
        }
      }
    }

    if (p) {
      # The product of receiver-wise regression transitions is reversible
      # given the calendar hyperparameters. Correct for the reference path.
      base <- field + off - calendar + H * beta[-1] + c(Q %*% pool$calendar_mean)
      if (!is.null(history)) base <- base + history * history_slope
      proposal <- .agls_regMoves(rep(list(Q), k), y, base,
          rep(sqrt(pool$calendar_variance), k), c(gamma - pool$calendar_mean), Inf, .95)
      gamma1 <- matrix(proposal$b, p, k) + pool$calendar_mean
      calendar1 <- Q %*% gamma1
      if (!is.null(history)) calendar1 <- calendar1 + history * history_slope
      op <- off - calendar + calendar1
      rp <- reference(y, H, op, grid[index])
      ratio <- .agls_log_W(beta, rp$W) - .agls_log_W(beta, ref$W)
      if (is.finite(ratio) && ratio > -rexp(1)) {
        calendar <- calendar1
        gamma <- gamma1
        off <- op
        ref <- rp
      }
    }
    skip <- 1L + if (joint) p else 0L
    if (layout$dense) {
      D <- cbind(X, X * (ce * beta[-1]))
      regression <- rep(list(if (joint) cbind(1,Q,D) else cbind(1,D)), k)
    } else {
      regression <- .agls_packed_design(X, layout$cols, Q, ce * beta[-1], joint)
    }
    if (joint) {
      baseline <- field + pool$mean + c(Q %*% pool$calendar_mean)
      if (!is.null(history)) baseline <- baseline + history * history_slope
    }
    # Conditional on beta, the direct Poisson kernels factor by receiver.
    # Each receiver proposal is reversible for its Poisson x shrinkage
    # conditional. Correct each block for the reference RW density, whose
    # W depends on all regression coefficients but excludes the AR states.
    lp <- .agls_log_W(beta, ref$W)
    acc <- numeric(3)
    inner <- numeric(3)
    for (pass in 1:3) {
      s0 <- tau[1L + own] * exp(chi * feature)
      sd <- s0 * lambda
      calendar1 <- calendar
      if (pass == 2L && joint) {
        reg_b <- v <- numeric(2L * m + (p + 1L) * k)
        reg_b[pos_joint$base] <- c(rbind(alpha - pool$mean, gamma - pool$calendar_mean))
        reg_b[pos_joint$terms] <- pack(B, L / ce)
        v[pos_joint$base] <- rep(c(exp(pool$log_global), sqrt(pool$calendar_variance)), k)
        v[pos_joint$terms] <- sd[member]
        proposal <- .agls_regMoves(regression, y, baseline, v, reg_b, Inf, .95)
        base1 <- matrix(proposal$b[pos_joint$base], p + 1L, k)
        a1 <- base1[1L, ] + pool$mean
        gamma1 <- base1[-1L, , drop = FALSE] + pool$calendar_mean
        calendar1 <- Q %*% gamma1
        if (!is.null(history)) calendar1 <- calendar1 + history * history_slope
        mat <- proposal$b[pos_joint$terms]
        l1 <- lambda
      } else if (pass == 2L) {
        proposal <- .agls_regMoves(regression, y, field + calendar + pool$mean,
             prepend(exp(pool$log_global), sd[member], layout$reg_intercept),
             prepend(alpha - pool$mean, pack(B, L / ce), layout$reg_intercept), Inf, .95)
        a1 <- proposal$b[layout$reg_intercept] + pool$mean
        mat <- proposal$b[layout$reg_terms]
        l1 <- lambda
      } else {
        proposal <- .agls_pairMove(regression, y, sweep(field + calendar, 2, alpha, "+"), member, s0, d$slab,
                list(b = pack(B, L / ce), lambda = lambda), skip)
        a1 <- alpha
        mat <- proposal$b
        l1 <- proposal$lambda
      }
      inner[pass] <- proposal$acc
      B1 <- mat[layout$static]
      L1 <- mat[layout$dynamic] * ce
      off1 <- sweep(product(B1), 2, a1, "+") + calendar1
      H1 <- product(L1)
      blocks <- split(sample.int(k), rep_len(seq_len(if (k >= 30L) 10L else 5L), k))
      for (ix in blocks) {
        op <- off
        Hp <- H
        op[, ix] <- off1[, ix]
        Hp[, ix] <- H1[, ix]
        rp <- reference(y, Hp, op, grid[index])
        lp1 <- .agls_log_W(beta, rp$W)
        if (is.finite(lp1) && lp1 - lp > -rexp(1)) {
          acc[pass] <- acc[pass] + length(ix) / k
          alpha[ix] <- a1[ix]
          if (joint && pass == 2L) {
            gamma[, ix] <- gamma1[, ix]
            calendar[, ix] <- calendar1[, ix]
          }
          entries <- unlist(layout$by_target[ix], use.names = FALSE)
          B[entries] <- B1[entries]
          L[entries] <- L1[entries]
          lambda[entries] <- l1[entries]
          off <- op
          H <- Hp
          ref <- rp
          lp <- lp1
        }
      }
      ss <- .agls_scales(c(B^2 + (L / ce)^2), c(lambda), tau, chi, feature, own, rate, learn)
      tau <- ss$tau
      chi <- ss$chi
      lambda <- ss$lambda
    }
    sd <- ss$s * lambda
    if (cfg$expanded) {
      for (j in 1:2) {
        group <- if (j == 1L) !own else own
        mv <- .agls_global_move(X, layout, group, y, field, B, L, off, H,
                                tau[j], beta, ref, grid[index], reference)
        if (!is.null(mv)) {
          B[group] <- B[group] * mv$r
          L[group] <- L[group] * mv$r
          sd[group] <- sd[group] * mv$r
          tau[j] <- mv$tau
          off <- mv$off
          H <- mv$H
          ref <- mv$ref
          lp <- .agls_log_W(beta, ref$W)
        }
      }
    }
    # Translate the whole path and compensate B. Gaussian full conditional
    # for the translation with a Metropolis correction for changing W.
    J <- 1 + sum((L / sd)^2)
    shift <- rnorm(1, (-beta[1] + sum(B * L / sd^2)) / J, 1 / sqrt(J))
    op <- off - shift * H
    rp <- reference(y, H, op, grid[index])
    lp1 <- .agls_log_W(beta, rp$W)
    if (is.finite(lp1) && lp1 - lp > -rexp(1)) {
      beta <- beta + shift
      B <- B - shift * L
      off <- op
      ref <- rp
      lp <- lp1
    }
    # Scale interweaving L -> exp(u)L and beta -> exp(-u)beta. Include
    # the Jacobian for all admitted loadings and n+1 states in this reversible move.
    for (sweep_id in 1:3) {
      u <- rnorm(1, sd = 1.6 / sqrt(m))
      H1 <- H * exp(u)
      betap <- beta * exp(-u)
      rp <- reference(y, H1, off, grid[index])
      lp1 <- .agls_log_W(betap, rp$W)
      ratio <- lp1 - lp + u * (m - n - 1) - .5 * (expm1(2 * u) * sum((L / (ce * sd))^2) + expm1(-2 * u) * beta[1]^2)
      if (is.finite(ratio) && ratio > -rexp(1)) {
        beta <- betap
        H <- H1
        L <- L * exp(u)
        ref <- rp
        lp <- lp1
      }
    }
    # ref is already current for the sampled discount.
    refs <- lapply(seq_along(grid), function(j) if (j == index) ref else reference(y, H, off, grid[j]))
    Ws <- vapply(refs, "[[", numeric(n), "W")
    active <- off + field
    beta <- .agls_rwSlice(y, active, H, ref$W, beta)
    step <- .agls_rwMove(y, active, H, Ws, beta, index)
    beta <- step$beta
    index <- step$index
    ref <- refs[[index]]
    stopifnot(all(is.finite(beta)), all(lambda > 0), max(abs(H - product(L))) < 1e-8,
              max(abs(off - calendar - sweep(product(B), 2, alpha, "+"))) < 1e-8)

    if (cfg$interweave) {
      coupled <- .agls_coupledMove(y, off + .agls_project(A * f) + exposure, H, ref$W, beta, h, phi, q, .90)
      beta <- coupled$beta
      h <- coupled$h
      # Only complete source columns permit a receiver-common translation.
      # Sparse dictionaries still use the level/factor and ancillary moves.
      if (layout$dense) {
        shared <- .agls_location_move(y, X, matrix(B, k), matrix(L, k), h, H, off,
                                      matrix(sd, k), ce, beta, phi, q, grid[index], ref, reference)
        B <- c(shared$B)
        L <- c(shared$L)
        H <- shared$H
        off <- shared$off
        ref <- shared$ref
        h <- shared$h
      }
      if (!allocation) {
        nc <- .agls_ancillary(h, phi, q, y, off + H * beta[-1] + .agls_project(A * f) + exposure,
                               learn_phi = is.null(cfg$level_ar))
        h <- nc$h
        phi <- nc$phi
        q <- nc$q
        qt <- rep(q, n)
      }
      stopifnot(max(abs(H - product(L))) < 1e-8,
                max(abs(off - calendar - sweep(product(B), 2, alpha, "+"))) < 1e-8)
    }

    lag <- sweep(off - calendar, 2, alpha, "-") + H * beta[-1]
    path <- beta[-1L]
    amplitude <- sqrt((B + mean(path) * L)^2 + mean((path - mean(path))^2) * L^2)
    output <- c(slope_rms = .agls_rms(amplitude), varying_rms = .agls_rms(L) * .agls_rms(path - mean(path)),
         mean_fraction = mean(rowMeans(H)^2) / max(mean(H^2), .Machine$double.eps),
         tau = tau[1], tau_own = tau[2], chi = chi,
         if (!matched) c(tau_graph = global, rho = rho, phi = phi, q = q, h_last = h[n]),
         tau0 = exp(pool$log_global), intercept = pool$mean,
         if (!matched) c(amp_rms = .agls_rms(amp)),
         network_rms = .agls_rms(lag),
         if (!matched) c(state_rms = .agls_rms(.agls_project(A * f)), common_rms = .agls_rms(h)),
         b_rms = .agls_rms(B), ell_rms = .agls_rms(L), discount = grid[index], ref_m = ref$m, ref_C = ref$C,
         beta_sd = sd(beta[-1]), path_acc = step$acc, reg_acc = inner[2], pair_acc = mean(inner[-2]),
         ref_reg = acc[2], ref_pair = mean(acc[-2]))
    if (matched) {
      output <- c(output, sigma = sigma, omega = omega)
      if (random) output <- c(output, common_rms = sigma*sqrt(omega)*.agls_rms(h),
                              state_rms = sigma*sqrt(1-omega)*.agls_rms(f))
    }
    output <- setNames(as.numeric(output), sub("[.].*$", "", names(output)))
    stopifnot(!anyDuplicated(names(output)), all(is.finite(output)), matched || all(amp > 0), ref$C > 0)
    if (cfg$interweave) output <- c(output, joint_acc = coupled$acc)
    if (cfg$interweave && layout$dense) output <- c(output, location_acc = shared$acc)
    if (!is.null(history)) output <- c(output, history_slope = history_slope)

    if (!is.null(log_size)) output <- c(output, nb_size = size)
    if (it > burn && (it - burn) %% cfg$thin == 0L) {
      pos <- pos + 1L
      saved[[pos]] <- list(b = prepend(alpha, B, layout$intercept), ell = c(L), beta = beta,
          amps = if (!matched) amp, last = if (!matched) f[n,], pars = output, amplitude = c(amplitude))
      if (matched) saved[[pos]][c("amps", "last")] <- NULL
      if (p) saved[[pos]]$calendar <- c(gamma)
    }
    if (cfg$progress_every > 0L && (it %% cfg$progress_every == 0L || it == N))
      message(if (matched) cfg$matched else "Adaptive GLS", " chain ", chain_id, ", sweep ", it, " of ", N)
    if (!is.null(store) && (it %% store$checkpoint_every == 0L || it == N)) {
      if (pos > 0L) {
        draws <- .agls_bind(saved[seq_len(pos)])
        buffer <- .gls_write_draw_chunk(buffer, draws, pos,
                  burn + (buffer$n_saved + pos) * cfg$thin)
        pos <- 0L
      }
      record <- list(iteration = it, chain_id = chain_id, index = .gls_draw_chunks(buffer),
                     state = mget(state_names, envir = environment()),
                     rng = get(".Random.seed", envir = .GlobalEnv))
      .gls_commit_chain(record, directory)
    }
  }
  chain <- list(chain_id = chain_id, seed = seed, elapsed = unname(proc.time()[3] - start))
  if (is.null(store)) return(c(chain, .agls_bind(saved)))
  chain$draw_chunks <- .gls_draw_chunks(buffer)
  chain
}

.agls_bind <- function(draws) {
  fields <- names(draws[[1L]])
  setNames(lapply(fields, function(key) do.call(rbind, lapply(draws, "[[", key))), fields)
}
