# Exact discrete variance-path and allocation refresh at fixed
# E_t = H_t beta_t + a h_t 1 + b f_t.  The Poisson likelihood and the
# lognormal correction cancel.  Each column of Ws has equal prior mass
# and must be fixed conditional on the regression and other parameters.
.agls_collapsed_refresh <- function(H, beta, h, f, sigma, omega, precision, Ws, grid_tilt=NULL,
                                    graph_product=NULL) {
  n <- nrow(H)
  if (!is.matrix(Ws) || nrow(Ws) != n || !ncol(Ws) ||
      !all(is.finite(Ws) & Ws > 0) || !is.finite(sigma) || sigma <= 0 ||
      !is.finite(omega) || omega < 0 || omega >= 1)
    stop("Invalid collapsed RE variance paths or scales.")

  # As in .agls_path_refresh, split each row into a precision-weighted
  # average and contrasts. This avoids subtracting nearly equal terms
  # in a rank-one inverse when omega is close to one.
  q <- colSums(precision)
  s <- sum(q)
  if (!is.finite(s) || s <= 0) stop("Invalid RE graph precision.")
  q <- q/s
  a <- sigma*sqrt(omega)
  b <- sigma*sqrt(1-omega)
  sd0 <- sigma*sqrt(omega+(1-omega)/s)
  H0 <- H-H[, 1L]
  center <- c(H0 %*% q)
  x <- (H[, 1L]+center)/sd0
  fbar <- c(f %*% q)
  C <- (H0-center)/b
  CP <- if (is.null(graph_product)) C %*% precision else graph_product(C)
  J <- rowSums(CP*C)+x^2
  u <- rowSums(CP*(f-fbar))+x*((a*h+b*fbar)/sd0)

  # Integrate over increments delta from the current path z. The Gaussian
  # observation kernel is exp(u'delta - delta' diag(J) delta/2).
  # After marginalizing beta_0 the first variance is 1 + W_1. The score
  # for delta includes -Q_W z. Evaluating at the posterior mode in these
  # shifted coordinates preserves relative weights even for tiny sigma.
  z <- beta[-1L]
  dz <- c(z[1L], diff(z))
  lw <- vapply(seq_len(ncol(Ws)), function(i) {
    W <- Ws[, i]
    V <- W
    V[1L] <- 1+V[1L]
    r <- dz/V
    cond <- .agls_smooth_moments(J, u-r+c(r[-1L], 0), W)
    delta <- cond$mean[-1L]
    d <- dz+c(delta[1L], diff(delta))
    -.5*(sum(d^2/V)+sum(delta*(J*delta-2*u))+cond$logdet)
  }, 0.)
  if (!is.null(grid_tilt)) {
    if(length(grid_tilt)!=length(lw)) stop("Incorrect number of tilt weights.")
    lw <- lw+grid_tilt
  }
  if (!all(is.finite(lw))) stop("Invalid collapsed RE log weights.")
  index <- if (length(lw)==1L) 1L else sample.int(length(lw), 1L, prob=exp(lw-max(lw)))
  ans <- .agls_path_refresh(H, beta, h, f, sigma, omega, precision, Ws[, index])
  ans$index <- index
  ans$log_weights <- lw
  ans
}
