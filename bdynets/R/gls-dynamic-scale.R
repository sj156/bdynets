# Joint design-conditional prior. The former scale is the upper endpoint
# c0. Before the common design tilt c/c0 ~ Unif(0,1) and L|s,c is
# N(0,c^2 diag(s^2)). Static B|s is unchanged. At fixed L the tilt and
# the observation likelihood do not depend on c.
.agls_draw_loading_scale <- function(L, s, c0, current) {
  m <- length(L)
  a <- .5*sum((L/s)^2)
  if (!is.finite(a) || a<=0) stop("Invalid loading norm in dynamic scale update.")
  # Transform t = a/c^2. Its conditional is a gamma truncated from below.
  if (m>1L) {
    shape <- .5*(m-1)
    logtail <- stats::pgamma(a/c0^2,shape,lower.tail=FALSE,log.p=TRUE)
    if (is.finite(logtail)) {
      t <- stats::qgamma(logtail-rexp(1),shape,lower.tail=FALSE,log.p=TRUE)
      x <- sqrt(a/t)
      if (is.finite(x) && x>0 && x<=c0) return(x)
    }
  }
  .agls_slice(current,function(x)-m*log(x)-a/x^2,0,c0)
}

# Conditional grid update at fixed B, c*sqrt(W), sqrt(W)*L and
# beta/sqrt(W). If r=sqrt(W'/W), L and c divide by r, beta multiplies
# by r. The Jacobian r^(n-m) cancels the Gaussian normalizers.
# The loading-innovation penalty and all fitted rates are invariant.
# The initial state has variance one and is NOT a scaled RW increment.
.agls_shrink_grid <- function(beta0,ce,c0,W,index) {
  r <- sqrt(W/W[index])
  logp <- -.5*(r*beta0)^2
  logp[ce/r>c0] <- -Inf
  list(r=r,logp=logp)
}
