# A scalar denotes a legacy discount. The projected model discounts
# a unit reference variance independent of the last observation.
.agls_dynamics <- function(delta, scale, innovation_reference=NULL, common_loading_penalty=0) {
  if (is.null(scale)) return(delta)
  W <- (1-delta)/delta
  if (!is.null(innovation_reference)) {
    W0 <- (1-innovation_reference)/innovation_reference
    scale <- scale*sqrt(W0/W)
    if(!is.finite(scale^4) || scale^4==0) stop("Invalid effective innovation scale.")
  }
  out <- list(W=W, scale=scale)
  if (common_loading_penalty != 0)
    out$common_loading_penalty <- common_loading_penalty
  out
}

.agls_ref_path <- function(y, H, off, discount, keep_mean = FALSE) {
  if (!is.list(discount))
    return(.gls_reference(y, H, off, discount, c(0,1), keep_mean))
  # Joint tilt of the coefficient/shrinkage prior conditional on the
  # training design. The scale may depend on the grid point.
  z <- H / discount$scale
  z <- z*z
  penalty <- -.5*sum(z*z)
  # Projection onto the unit vector of common loadings, 1/sqrt(k).
  # This additional tilt leaves all zero-sum contrasts unpenalized.
  weight <- discount$common_loading_penalty
  if (!is.null(weight)) {
    common <- sqrt(ncol(H))*rowMeans(H)/discount$scale
    penalty <- penalty - .5*weight*sum(common^4)
  }
  list(W = rep.int(discount$W, nrow(y)), m = 0, C = 1, penalty = penalty)
}

.agls_penalty <- function(ref) if (is.null(ref$penalty)) 0 else ref$penalty

# At fixed loadings both tilt terms are homogeneous of degree minus
# four in the scale. Avoid a fresh pass over H for each candidate.
.agls_grid_penalties <- function(ref, scales, index) {
  ref$penalty * (scales[index]/scales)^4
}

.agls_log_ref <- function(beta, ref) {
  val <- .agls_log_W(beta, ref$W)
  if (is.null(ref$penalty)) val else val + ref$penalty
}

.agls_dynamics_score <- function(y,H,off,step2,discount,ref) {
  if (!is.list(discount))
    return(.agls_ref_score(y,H,off,step2,discount,ref$W,ref$mean_path,ref$C))
  grad <- (-2/discount$scale^4)*H*H*H
  weight <- discount$common_loading_penalty
  if (!is.null(weight)) {
    root <- sqrt(ncol(H))
    common <- root*rowMeans(H)/discount$scale
    # Each column has the same derivative of the common projection.
    grad <- grad - (2*weight/root/discount$scale)*common^3
  }
  list(off=0, H=grad)
}

# Change the innovation SD and path together, compensating the loadings.
# Integrate the local scales before proposing, then draw them conditionally
# on acceptance. The increment Jacobian cancels the RW normalization.
# The remaining Jacobian comes from the initial state and m loadings.
.agls_grid_transport <- function(B,L,beta,ref,base,ce,Wnew,combined=FALSE) {
  r <- sqrt(Wnew/ref$W[1L])
  prior <- function(l) .agls_pair_density(.5*((B/base)^2+(l/(ce*base))^2))
  lp <- L/r
  lr <- (1-length(L))*log(r) - .5*(r*r-1)*beta[1L]^2 +
    prior(lp)-prior(L) + (if(combined) 0 else ref$penalty*(r^(-4)-1))
  list(r=r, log_ratio=lr)
}
