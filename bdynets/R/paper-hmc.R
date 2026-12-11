# Joint HMC for the two free graph parameters in the D01 Exp-W v6 sampler.
# Coordinates are log(kappa) and log(h). The centered gate field is fixed.
.gmde_expw_hmc_geometry <- function(input, cfg) {
  stopifnot(cfg$nu == 3, cfg$tau > 0)
  ids <- order(input$ids)
  n <- length(ids)
  edges <- cbind(ids[-n], ids[-1L])
  adjacency <- input$adjacency
  stopifnot(n >= 2L, !anyDuplicated(input$ids), isSymmetric(adjacency),
            all(diag(adjacency) == 0), sum(adjacency != 0) == 2L * (n - 1L),
            all(adjacency[edges] == 1), all(input$edge_lengths[edges] > 0))
  # A constant Fisher preconditioner at the registered common reference.
  # Derivatives here set units only. The leapfrog force below is analytic.
  ref <- c(cfg$u0, 0)
  spectrum <- function(x)
    .gmde_dynamic_spectrum(input, "Exp-W", exp(x[2L]), cfg$nu, cfg$tau, x[1L])
  covariance <- function(x) {
    s <- spectrum(x)
    tcrossprod(sweep(s$vectors, 2, sqrt(s$variance), "*"))
  }
  s <- spectrum(ref)
  whiten <- sweep(s$vectors, 2, sqrt(s$variance), "/")
  step <- 1e-4
  derivatives <- vapply(1:2, function(j) {
    dx <- numeric(2L); dx[j] <- step
    deriv <- (covariance(ref + dx) - covariance(ref - dx)) / (2 * step)
    as.vector(crossprod(whiten, deriv %*% whiten))
  }, numeric(n*n))
  fisher <- cfg$K / 2 * crossprod(derivatives) + diag(c(1, exp(ref[2L])/2))
  list(ids = ids, distance = unname(input$edge_lengths[edges]), K = cfg$K,
       nu = cfg$nu, tau = cfg$tau, u0 = cfg$u0,
       transform = backsolve(chol(fisher), diag(2)), fisher = fisher)
}

.gmde_expw_hmc_laplacian_product <- function(x, edge_flux, shift) {
  n <- nrow(x)
  out <- shift * x
  out[-n, ] <- out[-n, , drop = FALSE] + edge_flux
  out[-1L, ] <- out[-1L, , drop = FALSE] - edge_flux
  out
}

.gmde_expw_hmc_target <- function(x, field, differences, graph) {
  # For nu=3, precision is (a I + L)^3/tau^2. Edge differences use path order.
  h <- exp(x[2L]); a <- 2 * graph$nu * exp(-2 * x[1L])
  if (!all(is.finite(c(h,a))) || min(h,a) <= 0) return(NULL)
  ratio <- graph$distance / h
  w <- exp(-ratio)
  dw <- numeric(length(w))
  finite <- is.finite(ratio)
  dw[finite] <- ratio[finite] * w[finite]
  n <- nrow(field)
  # Positive tridiagonal elimination and both derivatives of log determinant.
  ground <- a; gu <- -2*a; gv <- 0
  ld <- lu <- lv <- 0
  for (i in seq_along(w)) {
    pivot <- ground + w[i]
    ld <- ld + log(pivot)
    lu <- lu + gu / pivot
    lv <- lv + (gv + dw[i]) / pivot
    left <- w[i] / pivot
    right <- ground / pivot
    gu <- -2*a + left^2 * gu
    gv <- left^2 * gv + right^2 * dw[i]
    ground <- a + w[i] * right
  }
  ld <- ld + log(ground)
  lu <- lu + gu/ground
  lv <- lv + gv/ground
  Af <- .gmde_expw_hmc_laplacian_product(field, w*differences, a)
  dAf <- Af[-n,,drop=FALSE] - Af[-1L,,drop=FALSE]
  quad <- a * sum(Af^2) + sum(w * rowSums(dAf^2))
  AAf <- .gmde_expw_hmc_laplacian_product(Af, w*dAf, a)
  dAAf <- AAf[-n,,drop=FALSE] - AAf[-1L,,drop=FALSE]
  quad_v <- sum(dw * rowSums(2*differences*dAAf + dAf^2))
  adj <- 1/(2*graph$tau^2)
  fac <- graph$K * graph$nu / 2
  logp <- fac*ld - adj*quad - (x[1L]-graph$u0)^2/2 + (x[2L]-h)/2
  grad <- c(fac*lu + adj*6*a*sum(Af^2) - (x[1L]-graph$u0),
            fac*lv - adj*quad_v + (1-h)/2)
  if (!all(is.finite(c(logp,grad)))) return(NULL)
  list(logp = logp, grad = grad)
}

.gmde_expw_hmc_integrate <- function(x, momentum, epsilon, steps, graph, evaluate) {
  at <- evaluate(x)
  if (is.null(at)) return(NULL)
  force <- function(grad) drop(crossprod(graph$transform, grad))
  momentum <- momentum + epsilon/2 * force(at$grad)
  for (i in seq_len(steps)) {
    x <- x + epsilon * drop(graph$transform %*% momentum)
    at <- evaluate(x)
    if (is.null(at)) return(NULL)
    weight <- if (i == steps) 0.5 else 1
    momentum <- momentum + weight * epsilon * force(at$grad)
  }
  if (!all(is.finite(momentum))) return(NULL)
  list(x = x, momentum = -momentum, logp = at$logp)
}

.gmde_expw_hmc_move <- function(state, input, graph, epsilon, steps, momentum, log_uniform) {
  x <- c(state$u, log(state$h))
  field <- state$field[graph$ids, , drop = FALSE]
  differences <- field[-nrow(field), , drop=FALSE] - field[-1L,,drop=FALSE]
  evaluate <- function(pos) .gmde_expw_hmc_target(pos, field, differences, graph)
  candidate <- .gmde_expw_hmc_integrate(x, momentum, epsilon, steps, graph, evaluate)
  # Correct using the same spectral density used by v6, independently of the
  # determinant recursion and forces used to construct the volume-preserving map.
  exact <- function(pos, spec)
    .gmde_dynamic_gp_density(state$field, spec) - (pos[1L]-graph$u0)^2/2 +
    (pos[2L]-exp(pos[2L]))/2
  energy_error <- Inf
  if (!is.null(candidate)) {
    pos <- candidate$x
    spec <- tryCatch(.gmde_dynamic_spectrum(input, "Exp-W", exp(pos[2L]), graph$nu,
                                           graph$tau, pos[1L]), error = function(e) NULL)
    if (!is.null(spec)) {
      energy_error <- exact(x, state$spec) - exact(pos, spec) +
        (sum(candidate$momentum^2) - sum(momentum^2))/2
    }
  }
  if (!is.finite(energy_error)) energy_error <- Inf
  log_accept <- min(0, -energy_error)
  accept <- log_uniform < log_accept
  if (accept) {
    state$u <- pos[1L]
    state$h <- exp(pos[2L])
    state$spec <- spec
  }
  list(state=state, accepted=accept, probability=exp(log_accept),
       energy_error=energy_error, divergent=abs(energy_error)>1000)
}
