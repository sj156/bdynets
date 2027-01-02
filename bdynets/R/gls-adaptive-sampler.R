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
  DX[-1,] <- M[-1,] - (if(length(phi)==1L) phi else phi[-1L]) * M[-n,]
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
  lr <- .agls_log_ref(beta, r1) - .agls_log_ref(beta, ref)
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
  init_start <- proc.time()[[3L]]
  y <- d$Y
  matched <- !is.null(cfg$matched)
  work <- matched && isTRUE(cfg$expanded) && ncol(d$covariates)>0 && sum(y)>0
  random <- identical(cfg$matched, "RE-GLS")
  persistent <- !is.null(cfg$re_ar)
  learn_ar <- identical(cfg$re_ar,"learn")
  shrink_common <- isTRUE(cfg$common_shrinkage)
  time_ar <- NULL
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
  # Log masses are constant within a grid cell. Drop an equal weight
  # vector so that old, uniform-grid runs use exactly the same arithmetic.
  log_weights <- function(p) if (length(unique(p)) > 1L) log(p) else NULL
  lag_weight <- log_weights(cfg$discount_prior)
  level_weight <- log_weights(cfg$level_prior)
  # Disperse starts over the prior support, including for dense grids.
  initial_cell <- function(grid, w) {
    ord <- order(grid)
    p0 <- (((chain_id-1L) %% 4L)+.5)/4
    ord[which(cumsum(w[ord]) >= p0)[1L]]
  }
  projected <- !is.null(cfg$projected_scale)
  # Only the projected reference ignores the offset at fixed H and grid point.
  offset_reference <- function(candidate) {
    if (!projected || allocation) return(reference(y, H, candidate, dynamics[[index]]))
    # A path sign flip may have left m at negative zero. Match the
    # fresh projected reference exactly, including its positive zero.
    cached <- ref
    cached$m <- 0
    cached
  }
  combined <- !is.null(cfg$innovation_reference)
  common_penalty <- if (is.null(cfg$common_loading_penalty)) 0 else cfg$common_loading_penalty
  dynamics <- lapply(grid, .agls_dynamics, scale=cfg$projected_scale,
                     common_loading_penalty=common_penalty,
                     innovation_reference=cfg$innovation_reference)
  # Projected variance paths are constant throughout the chain. The
  # optional innovation-scaled design tilt is quartic at every grid point.
  fixed_W <- if (projected)
    matrix(rep(vapply(dynamics, "[[", 0., "W"), each=n), nrow=n)
  if (combined) grid_scales <- vapply(dynamics, "[[", 0., "scale")
  shrink <- isTRUE(cfg$dynamic_shrinkage)
  ce <- cfg$dynamic_loading_scale
  id <- c(1L, 3L, 2L, 4L)[(chain_id - 1L) %% 4L + 1L]
  seed <- cfg$seed + 10L + id + 4L * ((chain_id - 1L) %/% 4L)
  N <- cfg$n_iter
  burn <- cfg$burn_mcmc
  keep <- (N - burn) %/% cfg$thin
  buffer <- .gls_draw_buffer(store, chain_id, keep)
  saved <- vector("list", buffer$capacity)
  first <- 1L
  pos <- 0L
  previous <- NULL
  if (!is.null(store)) {
    directory <- file.path(store$checkpoint_dir, buffer$chain)
    if (!dir.exists(directory)) dir.create(directory)
    previous <- .gls_restore_chain(directory, store, chain_id)
    if (!is.null(previous)) {
      buffer[names(previous$index)] <- previous$index
      first <- previous$iteration + 1L
    }
  }
  # Older records lack the training summary. Replay their deterministic start
  # to recover diagnostics, then replace the state and RNG as before.
  restored <- !is.null(previous) && (!work || !is.null(previous$initial$summary))
  set.seed(seed)
  rate <- d$rate
  cap <- .65
  t0 <- .15
  precision <- d$precision
  bridge <- if(!is.null(d$mode_groups)) .agls_bridge_factory(d,d$mode_groups)
  if (work) collinear <- .agls_contrasts(X, layout)
  # A fixed function of training X. No dependence on the current coefficients.
  use_flow <- work && length(collinear)>0L
  # Limit the dense Schur complement and time-by-regressor workspace.
  ds <- (p+1)*k + m + as.integer(!is.null(history))
  transport <- combined && use_flow && !random && ds<=384 && n*ds<=5e5
  if (work && random) re_blocks <- .agls_re_blocks(precision)
  gamma <- matrix(0, p, k)
  calendar <- if (p) Q %*% gamma else 0
  log_size <- tail_counts <- NULL
  if (!is.null(cfg$nb_size_prior)) {
    log_size <- .gls_initial_log_size(cfg$nb_size_prior, chain_id)
    tail_counts <- .gls_nb_tail(y)
  }
  pool <- .agls_initial_pool(y, id)
  alpha <- log(pmax(.5 / n, colMeans(y)))
  if (!restored && cfg$expanded && (p || !is.null(history))) {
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
  level_grid <- cfg$level_discount
  with_level <- !is.null(level_grid)
  if (with_level) {
    regional <- numeric(n)
    level_index <- if (is.null(level_weight)) 1L + (chain_id - 1L) %% length(level_grid) else
      initial_cell(level_grid,cfg$level_prior)
    totals <- rowSums(y)
    state_names <- c(state_names,"regional","level_index")
  }
  if (shrink) state_names <- c(state_names,"ce")
  if (matched) {
    # h and f are standardized innovations. Only the observation layer
    # sees the lognormal mean correction. The discount filter sees neither.
    sigma0 <- log(2) / qnorm(.975)
    sigma <- if (random) c(.09, .18, .32, .5)[id] else 0
    omega <- if (random) c(.2, .4, .6, .8)[id] else 0
    if (work && random && identical(cfg$work_prior, "graph")) omega <- 0
    volume <- mean(rowSums(y))
    log_re <- function() {
      if (!random) return(dyn)
      sigma * (sqrt(omega) * h + sqrt(1 - omega) * f) - .5 * sigma^2
    }
    if (persistent || shrink_common) {
      ar_prior <- if (is.null(cfg$work_prior)) "default" else cfg$work_prior
      # The same scale kernel handles independent effects at fixed phi = 0.
      effect_steps <- if (persistent) d$re_steps else rep.int(1L,n)
    }
    if (persistent) {
      re_phi <- if (learn_ar) c(-.35, .35, 0, .6)[id] else cfg$re_ar
      state_names <- c(state_names,"re_phi")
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
  if (!restored) lambda <- abs(rcauchy(m))
  B <- L <- numeric(m)
  member <- layout$member
  index <- if (id == 1L) 1L else which.min(abs(grid - .98))
  if (!restored) beta <- .agls_start_path(X, y, id)
  proposal_step <- .95
  initial <- previous$initial
  if (work) {
    state_names <- c(state_names, "proposal_step")
    if (use_flow) {
      state_names <- c(state_names, "flow_eps")
      flow_eps <- min(.45, 1.55/((1+p)*k+2*m)^.25)
    }
  }
  if (work && !restored) {
    # All starts use only training responses and training-scaled covariates.
    # Each chain has its own random candidates and independently dispersed scales.
    start_grid <- if (is.null(lag_weight)) grid else
      grid[which.min(abs(grid-sum(grid*cfg$discount_prior)))]
    warm <- if (common_penalty>0)
      .agls_training_start(y,X,Q,history,layout,ce,start_grid,random,id,cfg$projected_scale,
                           cfg$innovation_reference,common_penalty)
    else if (combined)
      .agls_training_start(y,X,Q,history,layout,ce,start_grid,random,id,cfg$projected_scale,cfg$innovation_reference)
    else if (projected)
      .agls_training_start(y,X,Q,history,layout,ce,start_grid,random,id,cfg$projected_scale)
    else .agls_training_start(y,X,Q,history,layout,ce,start_grid,random,id)
    if(!is.null(warm)){
      index <- warm$index
      alpha <- warm$alpha
      gamma <- warm$gamma
      history_slope <- warm$slope
      calendar <- Q %*% gamma
      if(!is.null(history)) calendar <- calendar + history_slope*history
      pool$mean <- mean(alpha)
      pool$calendar_mean <- rowMeans(gamma)
      B <- warm$B
      # The likelihood is unchanged along this initial sign/scale orbit.
      mult <- sample(c(-1,1),1L)*exp(rnorm(1L,sd=.25))
      beta <- warm$beta*mult
      L <- warm$L/mult
      # Disperse the shape of L and the path itself, not just their
      # interchangeable sign and scale. Bound the change in log intensity.
      if (use_flow) {
        dl <- rnorm(m,sd=.30*sqrt(mean(L^2)))
        db <- cumsum(rnorm(n+1L))
        db <- .25*stats::sd(beta)*(db-mean(db))/stats::sd(db)
        add <- product(dl)
        h0 <- product(L)
        scale <- max(1, 2*max(abs(add*beta[-1L])+abs(h0*db[-1L])+abs(add*db[-1L])))
        beta <- beta + db/scale
        L <- L + dl/scale
      }
      lambda <- sqrt(1+(B^2+(L/ce)^2)/(tau[1L+own]*exp(chi*feature))^2)
      if(random){
        mu0 <- exp(pmin(25,warm$off+warm$H*warm$beta[-1L]))
        D0 <- max(1/volume, sum((y-mu0)^2-y)/sum(mu0^2))
        sigma <- sqrt(log1p(D0))*exp(rnorm(1,sd=.2))
      }
    }
    index <- 1L+(chain_id-1L)%%length(grid)
    proposal_step <- .65
  }
  if (!restored && !is.null(lag_weight))
    index <- initial_cell(grid,cfg$discount_prior)
  if (!restored) {
    # Avoid singular initial scale conditionals following a rejected proposal.
    if (work || combined) B <- B + sqrt(.Machine$double.eps)*pmin(1,lambda)
    if (shrink && all(L == 0)) L <- ce*sqrt(.Machine$double.eps)*pmin(1,lambda)
    H <- product(L)
    if (work) {
      summary0 <- c(discount=grid[index],history=history_slope,
          sigma=sigma,intercept_sd=exp(pool$log_global),path_sd=stats::sd(beta),
          mean_fraction=mean(rowMeans(H)^2)/max(mean(H^2),.Machine$double.eps))
      if (persistent) summary0 <- c(summary0, re_phi=re_phi)
      initial <- list(summary=summary0, scores=warm$scores)
      warm <- NULL
    }
  }
  if (is.null(previous)) {
    off <- sweep(product(B), 2, alpha, "+") + calendar
    ref <- reference(y, H, off, dynamics[[index]])
  } else {
    if (!setequal(state_names, names(previous$state)) || !is.integer(previous$rng) ||
        !length(previous$rng)) stop("Incomplete adaptive GLS checkpoint.")
    list2env(previous$state, envir = environment())
    assign(".Random.seed", previous$rng, envir = .GlobalEnv)
  }

  transpose <- use_flow && first <= N && .agls_transpose_gram()
  graph_product <- if (random && first <= N && (use_flow || (projected && !persistent)))
    .agls_precision_product(precision)
  if (work && !is.null(history) && first <= N && N > 1L) {
    N0 <- cbind(1, Q)
    # The prior diagonal changes each sweep. Only cache the fixed data terms.
    history_terms <- function(j) {
      ix <- layout$by_target[[j]]
      M <- cbind(N0, X[, layout$predictor[ix], drop = FALSE])
      mw <- M * y[, j]
      list(gram = crossprod(M, mw), rhs = crossprod(mw, history[, j]))
    }
    width <- p + 1 + lengths(layout$by_target)
    # Bound retained doubles to 64 MiB per worker on very wide designs.
    hist_cache <- if (sum(width * (width + 1)) <= 2^23) lapply(seq_len(k), history_terms)
  }
  # Count retained draws as each chunk is packed, without rereading paths
  # at fit completion. Older checkpoints use the fallback in .agls_warn_boundary.
  if (with_level && !is.null(store))
    boundary_counts <- if (buffer$n_saved == 0L) c(lag=0, level=0, n=0) else previous$boundary_counts
  timing <- previous$timing
  if (is.null(timing)) timing <- c(initialization = 0, sampling = 0)
  previous <- NULL
  start <- proc.time()[[3L]]
  if (first <= N || !restored)
    timing["initialization"] <- timing["initialization"] + (start - init_start)
  sampling_seconds <- function() timing[["sampling"]] + (proc.time()[[3L]] - start)
  if (first <= N) for (it in seq.int(first, N)) {
    # Temporary initialization constraint only. All retained sweeps update
    # both the common and contrast directions of the loading matrix.
    if (it <= cfg$center_sweeps && layout$dense) {
      L <- L - rowMeans(matrix(L, nrow = k))
      H <- product(L)
      ref <- reference(y, H, off, dynamics[[index]])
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
      mu <- if (with_level) exp(off + H * beta[-1] + log_re() + regional) else
        if (matched) exp(off + H * beta[-1] + log_re()) else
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
    if (with_level) {
      # Conditional on the NB exposures (unity in Poisson), the shared
      # level has one Poisson sufficient statistic per time point. Keep
      # it with the fixed log exposure for all subsequent likelihood moves.
      level_step <- .agls_levelBlock(totals, off + H * beta[-1L] + log_re() + exposure,
                                    regional, level_index, level_grid, cfg$level_scale, level_weight, cfg$level_initial_sd)
      regional <- level_step$level
      level_index <- level_step$index
      exposure <- exposure + regional
    }
    if(work && !is.null(history)){ mu <- exp(off+H*beta[-1]+log_re()+exposure)
      # All directions depend only on fixed data and unaltered parameters.
      if (it > 1L) {
        sB <- tau[1L + own] * exp(chi * feature) * lambda
        i0 <- seq_len(p+1L)
        C0 <- matrix(0,p+1L,k)
        cb <- numeric(m)
        var0 <- c(exp(2*pool$log_global),pool$calendar_variance)
        for(jj in 1:k){
          jx <- layout$by_target[[jj]]
          terms0 <- if (is.null(hist_cache)) history_terms(jj) else hist_cache[[jj]]
          P0 <- terms0$gram + diag(1/c(var0,sB[jx]^2))
          sc0 <- 1/sqrt(diag(P0))
          coef0 <- sc0 * drop(solve(P0*outer(sc0,sc0),sc0 * terms0$rhs))
          C0[,jj] <- coef0[i0]
          cb[jx] <- coef0[-i0]
        }
        dir0 <- history - N0 %*% C0 - product(cb)
        c0 <- rowMeans(C0)
        dev0 <- C0 - c0
        priorP <- c(1/9,rep(1,p))
        mean0 <- c(pool$mean,pool$calendar_mean)
        b0 <- rbind(alpha,gamma)-mean0
        J0 <- 1 + sum(priorP*c0^2)+sum(dev0^2/var0)+sum((cb/sB)^2)
        g0 <- -history_slope + sum(priorP*c0*(mean0-c(pool$prior_mean,rep(0,p)))) +
          sum(b0*dev0/var0)+sum(B*cb/sB^2)
        scale0 <- 2.2/sqrt(J0+sum(y*dir0^2))
        accept0 <- 0
        for (repetition in 1:2) {
          u0 <- rnorm(1,sd=scale0)
          delta0 <- u0*dir0
          op <- off + delta0
          rp <- offset_reference(op)
          lp0 <- .agls_log_ref(beta, rp) - .agls_log_ref(beta, ref)
          lograt <- sum(y*delta0 - mu*expm1(delta0))+
             u0*(g0-.5*u0*J0)+lp0
          if(is.finite(lograt) && lograt > -rexp(1)){
            history_slope <- history_slope+u0
            alpha <- alpha-C0[1,]*u0
            gamma <- gamma-C0[-1,,drop=FALSE]*u0
            pool$mean <- pool$mean-c0[1]*u0
            pool$calendar_mean <- pool$calendar_mean-c0[-1]*u0
            B <- B-cb*u0
            calendar <- Q %*% gamma+history*history_slope
            off <- op
            ref <- rp
            mu <- exp(off+H*beta[-1]+log_re()+exposure)
            g0 <- g0-J0*u0
            accept0 <- accept0+.5
            if (it<30L) stopifnot(max(abs(off-sweep(product(B),2,alpha,"+")-calendar))<1e-8)
          }
        }
      } else accept0 <- 0
    } else accept0 <- 0
    fixed <- off + H * beta[-1] + exposure
    if (matched) {
      if (random) {
        re <- if (persistent || shrink_common) {
          mv_ar <- ar_effects(y, fixed, h, f, precision, sigma, omega, volume, ar_prior,
                              if (persistent) re_phi else 0, if (persistent) cfg$re_phi_sd else 1,
                              learn_ar, effect_steps, shrink_common)
          if (persistent) {
            re_phi <- mv_ar$phi
            time_ar <- .agls_ar_time(re_phi,d$re_steps)
          }
          mv_ar
        } else if (is.null(cfg$work_prior)) .agls_matched_effects(y, fixed, h, f, precision, sigma, omega, sigma0) else
          if (cfg$work_prior == "graph") graph_effects(y, fixed, h, f, precision, sigma, omega, 1, volume) else
            variance_effects(y, fixed, h, f, precision, sigma, omega, 1/qnorm(.975), volume, cfg$work_prior=="adaptive")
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
    njoint <- 0L
    if (work && !is.null(history) && k>n && random) {
      # Counter the ridge between receiver heterogeneity, history and
      # network dispersion on short, wide panels.
      for (jpass in 1:6) {
        mvj <- .agls_dispersion_jump(y,field,off,H,beta,ref,dynamics[[index]],
          pool,alpha,history,history_slope,sigma,volume,cfg$work_prior,log_effect=log_re())
        if (!is.null(mvj) && mvj$log_ratio > -rexp(1L)) {
          pool <- mvj$pool; alpha <- mvj$alpha
          calendar <- calendar + history*(mvj$slope-history_slope)
          history_slope <- mvj$slope; sigma <- mvj$sigma
          off <- mvj$off; ref <- mvj$ref; field <- log_re()+exposure
          njoint <- njoint+1L
        }
      }
    }
    if (work && !is.null(history)) for (pass0 in seq_len(1L+min(5L,floor(k/n)))) {
      mv0 <- .agls_sparse_transport(y, field, off, H, beta, ref, dynamics[[index]], pool, alpha, history, history_slope)
      if (!is.null(mv0)) {
        pool <- mv0$pool
        alpha <- mv0$alpha
        calendar <- calendar + history * (mv0$slope - history_slope)
        history_slope <- mv0$slope
        off <- mv0$off
        ref <- mv0$ref
      }
    }
    if (cfg$expanded) {
      mv <- .agls_intercept_move(pool, alpha, history, history_slope, y,
                                  field + off + H * beta[-1L])
      if (!is.null(mv)) {
        op <- off + mv$delta
        rp <- offset_reference(op)
        ratio <- .agls_log_ref(beta, rp) - .agls_log_ref(beta, ref)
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

    if (with_level) {
      # A common regression shift and the opposite level shift preserve
      # every rate. The prior on the first level fixes the origin. A
      # static component only admits the intercept direction.
      delta_h <- level_grid[level_index]
      vary <- p>0L && delta_h<1
      M <- if (vary) cbind(1,Q) else matrix(1,n,1)
      center <- c(pool$mean, if (vary) pool$calendar_mean)
      qs <- c(cfg$level_initial_sd, rep(if (vary)
        cfg$level_scale*sqrt((1-delta_h)/delta_h) else 1,n-1L))
      mv <- .agls_move_center(regional, center, c(pool$prior_mean,rep(0,ncol(M)-1L)),
                              c(3,rep(1,ncol(M)-1L)), M, 1, qs)
      delta <- mv$center - center
      change <- regional - mv$level
      pool$mean <- mv$center[1L]
      alpha <- alpha + delta[1L]
      if (vary) {
        pool$calendar_mean <- mv$center[-1L]
        gamma <- gamma + delta[-1L]
        calendar <- calendar + (change-delta[1L])
      }
      regional <- mv$level
      off <- off + change
      exposure <- exposure - change
      field <- field - change
    }

    accepted <- FALSE
    if (work && random && omega > 0) {
      stopifnot(p>0L)
      M <- cbind(1,Q)
      center <- c(pool$mean,pool$calendar_mean)
      a <- sigma * sqrt(omega)
      move <- .agls_move_center(a*h, center, c(pool$prior_mean,rep(0,p)),
                                c(3,rep(1,p)), M, if(persistent) time_ar$r else 0,
                                if(persistent) a*time_ar$sd else a)
      delta <- move$center - center
      change <- c(M %*% delta)
      rp <- offset_reference(off + change)
      accepted <- .agls_log_ref(beta, rp) - .agls_log_ref(beta, ref) > -rexp(1)
      if (accepted) {
        original <- off + field
        alpha <- alpha + delta[1L]
        pool$mean <- pool$mean + delta[1L]
        pool$calendar_mean <- pool$calendar_mean + delta[-1L]
        gamma <- gamma + delta[-1L]
        calendar <- calendar + (change-delta[1L])
        h <- move$level / a
        off <- off + change
        ref <- rp
        field <- log_re() + exposure
        stopifnot(max(abs(original - off - field)) < 1e-9)
      }
    }
    if (!matched) {
      shift_calendar <- cfg$expanded && p > 0
      M <- if (shift_calendar) cbind(1, Q) else matrix(1, n, 1)
      center <- c(pool$mean, if (shift_calendar) pool$calendar_mean)
      move <- .agls_move_center(h, center, c(pool$prior_mean, rep(0, ncol(M)-1L)),
                                c(3, rep(1, ncol(M)-1L)), M, phi, qt)
      delta <- move$center - center
      change <- c(M %*% delta)
      rp <- offset_reference(off + change)
      if (.agls_log_ref(beta, rp) - .agls_log_ref(beta, ref) > -rexp(1)) {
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
        rp <- offset_reference(op)
        ratio <- .agls_log_ref(beta, rp) - .agls_log_ref(beta, ref)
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
      rp <- offset_reference(op)
      ratio <- .agls_log_ref(beta, rp) - .agls_log_ref(beta, ref)
      if (is.finite(ratio) && ratio > -rexp(1)) {
        calendar <- calendar1
        gamma <- gamma1
        off <- op
        ref <- rp
      }
    }
    standard <- !use_flow || it <= 12L || it %% 8L == 0L
    if (standard) {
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
    }
    # Conditional on beta, the direct Poisson kernels factor by receiver.
    # Each receiver proposal is reversible for its Poisson x shrinkage
    # conditional. Correct each block for the reference RW density, whose
    # W depends on all regression coefficients but excludes the AR states.
    lp <- .agls_log_ref(beta, ref)
    acc <- numeric(3)
    inner <- numeric(3)
    for (pass in if (standard) 1:3 else integer()) {
      s0 <- tau[1L + own] * exp(chi * feature)
      sd <- s0 * lambda
      calendar1 <- calendar
      if (pass == 2L && joint) {
        reg_b <- v <- numeric(2L * m + (p + 1L) * k)
        reg_b[pos_joint$base] <- c(rbind(alpha - pool$mean, gamma - pool$calendar_mean))
        reg_b[pos_joint$terms] <- pack(B, L / ce)
        v[pos_joint$base] <- rep(c(exp(pool$log_global), sqrt(pool$calendar_variance)), k)
        v[pos_joint$terms] <- sd[member]
        proposal <- .agls_regMoves(regression, y, baseline, v, reg_b, Inf, proposal_step)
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
      # More observations make a joint reference correction more restrictive.
      blocks_n <- if(work) min(k,24L,max(5L,ceiling(sqrt(n)))) else if(k>=30L)10L else 5L
      blocks <- split(sample.int(k), rep_len(seq_len(blocks_n), k))
      for (ix in blocks) {
        op <- off
        Hp <- H
        op[, ix] <- off1[, ix]
        Hp[, ix] <- H1[, ix]
        rp <- reference(y, Hp, op, dynamics[[index]])
        lp1 <- .agls_log_ref(beta, rp)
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
    if (!standard) {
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
                                tau[j], beta, ref, dynamics[[index]], reference)
        if (!is.null(mv)) {
          B[group] <- B[group] * mv$r
          L[group] <- L[group] * mv$r
          sd[group] <- sd[group] * mv$r
          tau[j] <- mv$tau
          off <- mv$off
          H <- mv$H
          ref <- mv$ref
          lp <- .agls_log_ref(beta, ref)
        }
      }
    }
    if(work){
      if(standard && it <= floor(.75 * burn)) {
        # Adapt only during warmup, with a deterministic freeze time.
        gain <- 1.5 / (10+it)^.6
        proposal_step <- max(.03,min(.995, proposal_step * exp(gain*(acc[2]*inner[2]-.48))))
      }
      # In wide panels refresh the shared scales more often.
      for (lag_sweep in seq_len(if (ncol(y) > nrow(y)) 7L else 1L)) {
        mv2 <- .agls_lag_transport(X, layout, y, field, B, L, off, H, tau, lambda, chi, feature, own, rate, ce, beta, ref, dynamics[[index]])
        if (!is.null(mv2)) {
          B <- mv2$B; L <- mv2$L; off <- mv2$off; H <- mv2$H
          lambda <- mv2$lambda; tau <- mv2$tau; chi <- mv2$chi; sd <- mv2$sd
          ref <- mv2$ref; lp <- .agls_log_ref(beta, ref)
        }
      }
    }
    if (work && random && standard && it %% 2L==0L) {
      mr <- .agls_re_regression(y, X, Q, layout, regression, pool, sd, ce, alpha, gamma, B, L,
        calendar, off, H, beta, f, sigma*sqrt(1-omega), precision, re_blocks, ref, dynamics[[index]], time_ar)
      alpha <- mr$alpha; gamma <- mr$gamma; B <- mr$B; L <- mr$L; calendar <- mr$calendar
      off <- mr$off; H <- mr$H; f <- mr$f; ref <- mr$ref; lp <- mr$lp
      field <- log_re() + exposure
    }
    if (use_flow && standard) {
      cmv <- .agls_contrast_move(collinear, X, layout, y, field, off, H, B, L,
                                 beta, ref, dynamics[[index]], sd, ce)
      B <- cmv$B; L <- cmv$L; off <- cmv$off; H <- cmv$H
      ref <- cmv$ref; lp <- cmv$lp
    }
    if (use_flow) {
      # Update all receiving equations together. A smaller fraction of
      # sweeps retains the single-pair and joint local-scale proposals.
      # At fixed z, conditioning is useful when graph innovation
      # variance is appreciable compared to Poisson observation variance.
      # This choice depends only on quantities held fixed in both moves.
      # The auxiliary HMC marginalization assumes time-independent errors.
      # The AR path has its own joint refresh below. Use full HMC here.
      collapse <- random && !persistent && sigma^2*(1-omega)*volume/k>.25 && it%%4L==0L
      prop <- .agls_flow(y,X,Q,layout,sd,ce,pool,beta,B,L,alpha,gamma,
             off,H,ref,field,f,sigma*sqrt(1-omega),precision,dynamics[[index]],
             flow_eps*runif(1,.85,1.15),if(random)sample(6:11,1L) else sample(4:7,1L),h=h,common=sigma*sqrt(omega),collapse=collapse,
             time_ar=time_ar,graph_product=graph_product,transpose=transpose)
      if (prop$accept) {
        alpha <- prop$alpha; gamma <- prop$gamma; B <- prop$B; L <- prop$L
        calendar <- Q %*% gamma
        if (!is.null(history)) calendar <- calendar + history_slope*history
        off <- prop$off; H <- prop$H; ref <- prop$ref; lp <- prop$lp
        beta <- prop$beta; f <- prop$f; h <- prop$h; field <- log_re() + exposure
      }
      if (it <= floor(.75*burn)) {
        gain <- 1.8/(10+it)^.6
        flow_eps <- max(.003,min(.6,flow_eps*exp(gain*(prop$acc-.8))))
      }
    }
    if (transport && it%%2L==0L) {
      tr <- .agls_path_transport(y,X,Q,layout,sd,pool,beta,B,alpha,gamma,
                      off,H,field,ref$W,history,history_slope,
                      runif(1,.85,1.15)*1.4/ds^.25,sample(4:7,1L))
      if(!is.null(tr) && tr$accept){
        alpha <- tr$alpha; gamma <- tr$gamma; B <- tr$B; off <- tr$off
        beta <- tr$beta; history_slope <- tr$slope
        calendar <- Q %*% gamma
        if(!is.null(history)) calendar <- calendar + history_slope*history
        lp <- .agls_log_ref(beta,ref)
      }
    }
    # Translate the whole path and compensate B. Gaussian full conditional
    # for the translation with a Metropolis correction for changing W.
    J <- 1 + sum((L / sd)^2)
    shift <- rnorm(1, (-beta[1] + sum(B * L / sd^2)) / J, 1 / sqrt(J))
    op <- off - shift * H
    rp <- offset_reference(op)
    lp1 <- .agls_log_ref(beta, rp)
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
      rp <- reference(y, H1, off, dynamics[[index]])
      lp1 <- .agls_log_ref(betap, rp)
      ratio <- lp1 - lp + u * (m - n - 1) - .5 * (expm1(2 * u) * sum((L / (ce * sd))^2) + expm1(-2 * u) * beta[1]^2)
      if (is.finite(ratio) && ratio > -rexp(1)) {
        beta <- betap
        H <- H1
        L <- L * exp(u)
        ref <- rp
        lp <- lp1
      }
    }
    if (use_flow && random) {
      gp <- tau[1L+own]*exp(chi*feature)
      af <- .agls_affine(y,X,layout,B,L,beta,H,off,ref,dynamics[[index]],gp,ce)
      if (!is.null(af)) {
        B <- af$B; L <- af$L; beta <- af$beta; H <- af$H; off <- af$off
        ref <- af$ref; lambda <- af$lambda; sd <- gp*lambda
      }
    }
    if (work && k>n) {
      gp <- tau[1L+own]*exp(chi*feature)
      # The selection probabilities do not depend on lambda. Integrate
      # out each selected local scale and refresh it before reusing it.
      for (pass in 1:5) {
        i <- sample.int(m,1L,prob=.agls_pick_weight(L))
        jump <- .agls_load_jump(y,X,layout,field,B,L,beta,H,off,ref,
                     dynamics[[index]],gp,ce,i,rnorm(1,sd=1.5),runif(1)<.5)
        if (!is.null(jump) && jump$log_ratio > -rexp(1)) {
          local <- .agls_local_refresh(.5*((jump$B[i]/gp[i])^2+
                                         (jump$L[i]/(ce*gp[i]))^2))
          if (!is.null(local)) {
            B <- jump$B; L <- jump$L; beta <- jump$beta
            off <- jump$off; H <- jump$H; ref <- jump$ref
            lambda[i] <- local
          }
        }
      }
    }
    if (!is.null(bridge) && it%%8L==0L) {
      gp <- tau[1L+own]*exp(chi*feature)
      jmp <- .agls_bridge_step(bridge,y,X,layout,Q,history,field,dynamics[[index]],
        pool,gp,ce,B,L,beta,alpha,gamma,history_slope)
      if (!is.null(jmp) && jmp$accept) {
        B <- jmp$B; L <- jmp$L; alpha <- jmp$alpha; gamma <- jmp$gamma
        history_slope <- jmp$slope; calendar <- jmp$calendar
        beta <- jmp$beta; lambda <- jmp$lambda
        off <- jmp$off; H <- jmp$H; ref <- jmp$ref
        if (cfg$progress_every>0L) message("Accepted mode proposal, chain ",chain_id,", sweep ",it)
      }
    }
    # ref is already current for the sampled discount.
    if (!is.null(fixed_W)) {
      Ws <- fixed_W
    } else {
      refs <- lapply(seq_along(grid), function(j) if (j == index) ref else reference(y, H, off, dynamics[[j]]))
      Ws <- vapply(refs, "[[", numeric(n), "W")
    }
    active <- off + field
    beta <- .agls_rwSlice(y, active, H, ref$W, beta)
    # The innovation-scaled penalty depends on the index. Keep this step
    # conditional on it and update the grid with the loadings below.
    if (combined) {
      step <- .agls_rwMove(y, active, H, Ws[,index,drop=FALSE], beta, 1L)
      step$index <- index
    } else step <- .agls_rwMove(y, active, H, Ws, beta, index, lag_weight)
    beta <- step$beta
    index <- step$index
    if (is.null(fixed_W)) ref <- refs[[index]] else ref$W <- Ws[,index]
    if (combined && length(grid)>1L) {
      # Conditional on sqrt(W)*L, beta/sqrt(W) and the other coefficients.
      # The product penalty is identical across this conditional. Marginalize
      # local scales then regenerate them from their full conditional.
      gp <- tau[1L+own]*exp(chi*feature)
      scores <- vapply(Ws[1L,],function(w)
        .agls_grid_transport(B,L,beta,ref,gp,ce,w,TRUE)$log_ratio,0.)
      if (!is.null(lag_weight)) scores <- scores + lag_weight
      if(!all(is.finite(scores))) stop("Invalid rescaling probabilities.")
      alt <- sample.int(length(grid),1L,prob=exp(scores-max(scores)))
      if(alt!=index) {
        r <- sqrt(Ws[1L,alt]/Ws[1L,index])
        beta <- r*beta
        L <- L/r
        H <- H/r
        index <- alt
        ref <- reference(y,H,off,dynamics[[index]])
      }
      lambda <- .agls_local_refresh(.5*((B/gp)^2+(L/(ce*gp))^2))
      if (is.null(lambda)) stop("Invalid local scale after joint refresh.")
    } else if (projected && length(grid)>1L) {
      alt <- sample.int(length(grid)-1L,1L)
      if (alt>=index) alt <- alt+1L
      gp <- tau[1L+own]*exp(chi*feature)
      tilt <- .agls_grid_transport(B,L,beta,ref,gp,ce,Ws[1L,alt])
      if (!is.null(lag_weight))
        tilt$log_ratio <- tilt$log_ratio + (lag_weight[alt]-lag_weight[index])
      if (is.finite(tilt$log_ratio) && tilt$log_ratio > -rexp(1)) {
        cand <- L/tilt$r
        local <- .agls_local_refresh(.5*((B/gp)^2+(cand/(ce*gp))^2))
        if (is.null(local)) stop("Invalid local scale after variance transport.")
        lambda <- local
        L <- cand
        H <- H/tilt$r
        beta <- beta*tilt$r
        index <- alt
        ref <- reference(y,H,off,dynamics[[index]])
      }
    }
    if(matched && random) {
      # Joint conditional given the unshifted log rate. Change neither its
      # realized value nor the reference, which excludes these innovations.
      grid_tilt <- if (projected) lag_weight else NULL
      if (combined) {
        penalty <- .agls_grid_penalties(ref,grid_scales,index)
        grid_tilt <- if (is.null(grid_tilt)) penalty else grid_tilt + penalty
      }
      if (persistent) {
        mv <- .agls_ar_refresh(H,beta,h,f,sigma,omega,precision,
                 if(projected) Ws else matrix(ref$W,ncol=1L),
                 grid_tilt, re_phi, d$re_steps)
      } else if (projected) {
        mv <- .agls_collapsed_refresh(H,beta,h,f,sigma,omega,precision,Ws,
          grid_tilt, graph_product=graph_product)
      } else mv <- .agls_path_refresh(H,beta,h,f,sigma,omega,precision,ref$W)
      if (projected) {
        # The allocation changes the states but leaves H unchanged.
        index <- mv$index
        ref$W <- Ws[,index]
        ref$m <- 0
        if (combined) ref$penalty <- penalty[index]
      }
      beta <- mv$beta
      h <- mv$h
      f <- mv$f
      field <- log_re()+exposure
    }
    if (shrink) {
      gp <- tau[1L+own]*exp(chi*feature)
      ce <- .agls_draw_loading_scale(L,gp*lambda,cfg$dynamic_loading_scale,ce)
      if (length(grid)>1L) {
        z <- .agls_shrink_grid(beta[1L],ce,cfg$dynamic_loading_scale,Ws[1L,],index)
        if (!is.null(lag_weight)) z$logp <- z$logp + lag_weight
        alt <- sample.int(length(grid),1L,prob=exp(z$logp-max(z$logp)))
        if (alt!=index) {
          r <- z$r[alt]
          beta <- beta*r; ce <- ce/r; L <- L/r; H <- H/r
          index <- alt
          ref <- reference(y,H,off,dynamics[[index]])
        }
      }
    }
    if (with_level && random && omega>0 && sigma>0) {
      # Hold the sum of the persistent level and the fresh common shock
      # fixed. No count term or graph-field term changes in this Gibbs step.
      noise_sd <- sigma*sqrt(omega)
      total_common <- regional + noise_sd*h
      split_level <- .agls_levelSplit(total_common,noise_sd,level_grid,cfg$level_scale,level_weight,cfg$level_initial_sd)
      regional <- split_level$level
      level_index <- split_level$index
      h <- (total_common-regional)/noise_sd
    }
    if(work && runif(1)<.5){
      # Sample the exact sign symmetry jointly, including the final reference.
      beta <- -beta; L <- -L; H <- -H; ref$m <- -ref$m
    }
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
                                      matrix(sd, k), ce, beta, phi, q, dynamics[[index]], ref, reference)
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
      if (persistent) output <- c(output, re_phi=re_phi)
      if (random) output <- c(output, common_rms = sigma*sqrt(omega)*.agls_rms(h),
                              state_rms = sigma*sqrt(1-omega)*.agls_rms(f))
    }
    if (with_level) output <- c(output,level_last=regional[n],
      baseline_last=pool$mean+regional[n],level_discount=level_grid[level_index],
      level_acc=level_step$acc)
    if (shrink) output <- c(output, loading_scale=ce,innovation_ratio=ce*sqrt(ref$W[1L]))
    if (work) output <- c(output, proposal_step=proposal_step, history_move = accept0, calendar_move = as.numeric(accepted))
    output <- setNames(as.numeric(output), sub("[.].*$", "", names(output)))
    stopifnot(!anyDuplicated(names(output)), all(is.finite(output)), matched || all(amp > 0), ref$C > 0)
    if (work && !is.null(history) && k>n && random) output <- c(output, history_joint=njoint/6)
    if (use_flow) output <- c(output, flow_accept=as.numeric(prop$accept),
             flow_eps=flow_eps, regression_sweep=as.numeric(standard))
    if (transport) output <- c(output,path_step=as.numeric(it%%2L==0L),
      path_accept=as.numeric(it%%2L==0L && !is.null(tr) && tr$accept))
    keep_draw <- it > burn && (it - burn) %% cfg$thin == 0L
    if (keep_draw && work && length(grid)>1L) {
      # These conditional log odds are diagnostic only. For a constant
      # innovation variance the squared increments are sufficient. Keep
      # the original summation order for legacy runs without a level.
      if (with_level) {
        w <- Ws[1L,]
        lw <- -.5*(n*log(w)+sum(diff(beta)^2)/w)
      } else {
        lw <- vapply(seq_along(grid),function(j) .agls_log_W(beta,Ws[,j]),0.)
      }
      if (combined) lw <- lw+.agls_grid_penalties(ref,grid_scales,index)
      if (!is.null(lag_weight)) lw <- lw + lag_weight
      output <- c(output, discount_log_odds=lw[which.min(grid)]-max(lw[-which.min(grid)]))
    }
    if (cfg$interweave) output <- c(output, joint_acc = coupled$acc)
    if (cfg$interweave && layout$dense) output <- c(output, location_acc = shared$acc)
    if (!is.null(history)) output <- c(output, history_slope = history_slope)

    if (!is.null(log_size)) output <- c(output, nb_size = size)
    if (keep_draw) {
      pos <- pos + 1L
      saved[[pos]] <- list(b = prepend(alpha, B, layout$intercept), ell = c(L), beta = beta,
          amps = if (!matched) amp, last = if (!matched) f[n,], pars = output, amplitude = c(amplitude))
      if (matched) saved[[pos]][c("amps", "last")] <- NULL
      if (with_level) saved[[pos]]$level <- regional
      if (persistent) saved[[pos]]$last <- sigma*(sqrt(omega)*h[n]+sqrt(1-omega)*f[n,])
      if (p) saved[[pos]]$calendar <- c(gamma)
    }
    if (cfg$progress_every > 0L && (it %% cfg$progress_every == 0L || it == N))
      message(if (matched) cfg$matched else "Adaptive GLS", " chain ", chain_id, ", sweep ", it, " of ", N)
    if (!is.null(store) && (it %% store$checkpoint_every == 0L || it == N)) {
      if (pos > 0L) {
        draws <- .agls_bind(saved[seq_len(pos)])
        if (with_level && !is.null(boundary_counts))
          boundary_counts <- boundary_counts + .agls_boundary_counts(draws$pars, cfg)
        # Release the individual states as soon as the batch is packed.
        saved <- vector("list", buffer$capacity)
        buffer <- .gls_write_draw_chunk(buffer, draws, pos,
                  burn + (buffer$n_saved + pos) * cfg$thin)
        rm(draws)
        pos <- 0L
      }
      record <- list(iteration = it, chain_id = chain_id, index = .gls_draw_chunks(buffer),
                     initial = initial,
                     timing = c(initialization = timing[["initialization"]], sampling = sampling_seconds()),
                     state = mget(state_names, envir = environment()),
                     rng = get(".Random.seed", envir = .GlobalEnv))
      if (with_level) record$boundary_counts <- boundary_counts
      .gls_commit_chain(record, directory)
      # Report the same clock on fresh runs and on completed restarts.
      # The launcher's phase clock also includes publishing this last state.
      if (it == N) timing <- record$timing
      rm(record)
    }
  }
  if (is.null(store) && first <= N) timing["sampling"] <- sampling_seconds()
  chain <- list(chain_id = chain_id, seed = seed, elapsed = timing[["sampling"]])
  if (work) {
    chain$timing <- timing
    chain$initial_summary <- initial$summary
    chain$initial_scores <- initial$scores
  }
  if (is.null(store)) return(c(chain, .agls_bind(saved)))
  if (with_level) chain$boundary_counts <- boundary_counts
  chain$draw_chunks <- .gls_draw_chunks(buffer)
  chain
}

.agls_bind <- function(draws) {
  fields <- names(draws[[1L]])
  setNames(lapply(fields, function(key) do.call(rbind, lapply(draws, "[[", key))), fields)
}
