# For a Gaussian pair with scale s*lambda and lambda half Cauchy,
# x=1/lambda^2 has conditional density x^(1/2) exp(-a*x)/(1+x).
# Use the better of the shape 1/2 and 3/2 gamma envelopes.
.agls_local_refresh <- function(a) {
  if (any(!is.finite(a) | a<=0)) return(NULL)
  z <- numeric(length(a))
  todo <- seq_along(a)
  while(length(todo)) {
    small <- a[todo] < .5
    x <- rgamma(length(todo),1.5-small,rate=a[todo])
    ok <- runif(length(todo)) < ifelse(small,x,1)/(1+x)
    if (any(!is.finite(x)|x<=0)) return(NULL)
    z[todo[ok]] <- 1/sqrt(x[ok])
    todo <- todo[!ok]
  }
  z
}

# Log of the marginal pair prior, dropping constants at fixed global scale.
# The final expression uses a Mills ratio expansion to avoid cancellation.
.agls_pair_density <- function(a) {
  if (any(!is.finite(a) | a<=0)) return(-Inf)
  h <- a>1000
  w <- numeric(length(a))
  v <- a[!h]
  w[!h] <- log1p(-exp(.5*log(pi*v) + v + log(2) + stats::pnorm(-sqrt(2*v),log.p=TRUE)))
  t <- .5/a[h]
  w[h] <- log(t)+log1p(t*(-3+t*(15+t*(-105+t*(945-10395*t)))))
  sum(w-.5*log(a))
}

# Exact change along the affine symmetry of the predictor with all local
# scales integrated out. Any local scales subsequently used are refreshed
# under the final coefficients, including after a rejection.
.agls_affine <- function(y, X, layout, B,L,beta,H,off,ref,discount,s,ce) {
  m <- length(B); n <- nrow(y)
  rad <- function(B,L) .5*((B/s)^2+(L/(ce*s))^2)
  old <- .agls_pair_density(rad(B,L))
  if(!is.finite(old))return(NULL)
  W0 <- .agls_log_ref(beta, ref)
  for (i in 1:3) {
    u <- rnorm(1L,sd=2.4/sqrt(m))
    # Multiplicative scaling plus translation in the midpoint coordinates.
    # The inverse map has innovations (-u,-v).
    v <- rnorm(1L,sd=2/(ce*sqrt(m)))
    r <- exp(u)
    shift <- exp(.5*u)*v
    Lp <- L*r; Bp <- B-shift*L
    bp <- (beta+shift)/r
    Hp <- H*r; op <- off-shift*H
    prior <- .agls_pair_density(rad(Bp,Lp))
    if(!is.finite(prior))next
    rp <- .agls_ref_path(y,Hp,op,discount)
    W1 <- .agls_log_ref(bp, rp)
    lr <- prior-old+W1-W0+(m-n-1)*u+.5*(beta[1]^2-bp[1]^2)
    if (is.finite(lr)&&lr> -rexp(1L)) {
      B<-Bp; L<-Lp; beta<-bp; H<-Hp; off<-op; ref<-rp; W0<-W1; old<-prior
    }
  }
  lambda <- .agls_local_refresh(rad(B,L))
  if(is.null(lambda))return(NULL)
  list(B=B,L=L,beta=beta,H=H,off=off,ref=ref,lambda=lambda)
}
