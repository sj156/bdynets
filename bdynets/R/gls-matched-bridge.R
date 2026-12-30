# Frozen training-only proposals in coordinates invariant to factor sign.
# Each template uses its own covariance. A symmetric pair of template
# indices defines an affine bijection and its inverse.
.agls_bridge_factory <- function(fit,groups,sd_floor=.08) {
  k <- fit$layout$k; m <- fit$layout$m; p <- ncol(fit$covariates)
  l <- fit$layout
  if(length(groups)!=2L || m<2L || !is.list(groups))
    stop("Supply two pilot groups with at least two lag terms.")
  for(h in groups) {
    if(!is.list(h) || !all(vapply(h[c("b","ell","calendar","pars")],
        function(x)is.matrix(x)&&is.numeric(x)&&all(is.finite(x)),TRUE)) ||
       nrow(h$b)<2L || any(c(nrow(h$ell),nrow(h$calendar),nrow(h$pars))!=nrow(h$b)) ||
       ncol(h$b)!=k+m || ncol(h$ell)!=m || ncol(h$calendar)!=p*k ||
       !"history_slope"%in%colnames(h$pars))
      stop("Invalid pilot group dimensions or summary fields.")
  }
  centre <- function(h) {
    z <- h$ell
    u <- svd(z,nu=0,nv=1)$v[,1L]
    u
  }
  u <- lapply(groups,centre)
  u <- Reduce("+",lapply(u,function(v)if(sum(u[[1]]*v)<0)-v else v))
  u <- u/sqrt(sum(u^2))
  if(any(vapply(groups,function(h)any(abs(h$ell%*%u)<1e-12),TRUE)))
    stop("Degenerate pilot projection.")
  j <- which.max(abs(u))
  # Place the most variable quantities first. The remaining coordinates
  # are mapped conditionally via the triangular factors.
  proj <- function(B,L,alpha,gamma,slope){
    s <- sum(L*u); b <- sum(B*u)
    V <- L/s
    unname(c(log(abs(s)),b,slope,alpha,gamma,(B-b*V)[-j],V[-j]))
  }
  lift <- function(r,z) {
    s <- sign(z)*exp(r[1])
    V <- U <- numeric(m)
    V[-j] <- tail(r,m-1)
    V[j] <- (1-sum(V*u))/u[j]
    U[-j] <- head(tail(r,2*(m-1)),m-1)
    U[j] <- -sum(U*u)/u[j]
    list(B=U+r[2]*V,L=s*V,alpha=r[3+seq_len(k)],
         gamma=matrix(r[3+k+seq_len(p*k)],p,k),slope=unname(r[3]))
  }
  templates <- lapply(groups,function(h){
    X <- t(vapply(seq_len(nrow(h$b)),function(i)proj(h$b[i,l$terms],h$ell[i,],
         h$b[i,l$intercept],h$calendar[i,],h$pars[i,"history_slope"]),numeric(1+k+p*k+2*m)))
    J <- cov(X)
    z <- chol((1-sd_floor)*J+sd_floor*diag(pmax(diag(J),1e-12)))
    list(z=z,cen=colMeans(X),det=sum(log(diag(z))))
  })
  # With l = u'L, V = L/l, b = u'B and U = B-bV, one coordinate each
  # in V and U is redundant. At fixed sign the inverse Jacobian is
  # proportional to abs(l)^m for coordinates (log(abs(l)),b,U[-j],V[-j]).
  function(x,from,to,colour=TRUE) {
    z <- proj(x$B,x$L,x$alpha,x$gamma,x$slope)
    a <- templates[[from]]; b <- templates[[to]]
    w <- (z-a$cen)
    if(colour)w <- c(crossprod(b$z,forwardsolve(t(a$z),w)))
    r <- b$cen+w
    q <- lift(r,sum(x$L*u))
    q$jac <- m*(r[1]-z[1])+if(colour)b$det-a$det else 0
    q
  }
}

# Density and Laplace proposal conditional on all regression parameters.
# The full Poisson density corrects the Gaussian approximation.
.agls_bridge_path <- function(x,y,X,layout,Q,history,field,discount,pool,gp,ce,beta=NULL) {
  x$calendar <- Q%*%x$gamma+x$slope*history
  x$off <- sweep(.agls_product(X,x$B,layout),2,x$alpha,"+")+x$calendar
  H <- x$H <- .agls_product(X,x$L,layout)
  rp <- x$ref <- .agls_ref_path(y,H,x$off,discount)
  W <- rp$W
  a <- x$off+field
  v <- numeric(nrow(y))
  for(t in 1:30) {
    mu <- exp(a+H*v)
    D <- rowSums(mu*H^2)
    lin <- rowSums(H*(y-mu))+D*v
    z <- .agls_smooth_moments(D,lin,W)
    if(any(!is.finite(z$mean)))return(NULL)
    v1 <- z$mean[-1]
    if(max(abs(v1-v))<1e-8)break
    v <- v1
  }
  if(t==30)return(NULL)
  n <- length(W)
  if(is.null(beta))beta <- .agls_sample_moments(z$mean,z$gain,z$noise,z$var[n+1])
  e <- beta-z$mean
  var <- c(z$noise,z$var[n+1])
  lq <- -.5*sum(log(var)+c(e[-(n+1)]-z$gain*e[-1],e[n+1])^2/var)
  eta <- a+H*beta[-1]
  x$beta <- beta
  rad <- .5*((x$B/gp)^2+(x$L/(gp*ce))^2)
  x$radius <- rad
  base <- .agls_pair_density(rad)-
     .5*(sum((x$alpha-pool$mean)^2)*exp(-2*pool$log_global)+
         sum((x$gamma-pool$calendar_mean)^2/pool$calendar_variance)+x$slope^2)
  x$adjusted <- base+sum(y*eta-exp(eta))-.5*beta[1]^2+.agls_log_ref(beta,rp)-lq
  x
}
.agls_bridge_step <- function(map,y,X,layout,Q,history,field,discount,pool,gp,ce,
                       B,L,beta,alpha,gamma,slope,direction=sample.int(2L,2),colour=runif(1)<.5){
  state <- list(B=B,L=L,alpha=alpha,gamma=gamma,slope=slope)
  cand <- map(state,direction[1],direction[2],colour)
  if(!is.finite(cand$jac) || any(!is.finite(unlist(cand))))return(NULL)
  calc <- function(x,b=NULL).agls_bridge_path(x,y,X,layout,Q,history,field,discount,pool,gp,ce,b)
  new <- tryCatch(calc(cand),error=function(e)NULL)
  if(is.null(new))return(NULL)
  old <- tryCatch(calc(state,beta),error=function(e)NULL)
  if(is.null(old))return(NULL)
  new$lr <- new$adjusted-old$adjusted+new$jac
  new$accept <- is.finite(new$lr) && new$lr> -rexp(1)
  if(new$accept){
    new$lambda <- .agls_local_refresh(new$radius)
    if(is.null(new$lambda))return(NULL)
  }
  new
}
