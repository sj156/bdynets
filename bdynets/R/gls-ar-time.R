# Stationary unit-variance AR precision T = D' D for irregular observation gaps.
# D has diagonal 1/sd and subdiagonal -r/sd. All operations are O(n k).
.agls_ar_time <- function(phi,steps) {
  r <- c(0,phi^steps[-1L])
  sd <- sqrt((1-r)*(1+r))
  if(any(!is.finite(sd)|sd<=0))stop("Invalid RE time transition.")
  list(r=r,sd=sd)
}
.agls_ar_whiten <- function(x,time_ar) {
  n <- length(time_ar$r)
  z <- x
  z[-1L,] <- x[-1L,,drop=FALSE] - time_ar$r[-1L]*x[-n,,drop=FALSE]
  z/time_ar$sd
}
.agls_ar_prec <- function(x,time_ar) {
  n <- length(time_ar$r)
  dim0 <- dim(x)
  z <- .agls_ar_whiten(matrix(x,n),time_ar)/time_ar$sd
  z[-n,] <- z[-n,,drop=FALSE] - time_ar$r[-1L]*z[-1L,,drop=FALSE]
  if(is.null(dim0)) c(z) else z
}
