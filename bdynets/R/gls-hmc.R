# Explicit transpose won a paired benchmark on Apple silicon with the
# reference R BLAS. Leave other BLAS and nondefault arithmetic untouched.
.agls_transpose_gram <- function() {
  identical(Sys.info()[["sysname"]], "Darwin") &&
    identical(R.version$arch, "aarch64") &&
    identical(getOption("matprod"), "default") &&
    isTRUE(grepl("^libRblas([.]|$)", basename(extSoftVersion()["BLAS"])))
}

# Cache the nonzero structure once per chain. Common-direction corrections
# to the graph precision are dense and must keep their own matrix products.
.agls_precision_product <- function(precision) {
  k <- ncol(precision)
  active <- precision != 0
  if (sum(active) > length(active)/2) return(NULL)
  edge <- which(active, arr.ind = TRUE)
  from <- unname(edge[, 1L])
  to <- unname(edge[, 2L])
  value <- precision[edge]
  function(x) .gls_multiply(x, from, to, value, k)
}

# Preconditioned regression dynamics. Hold the scalar path, shrinkage
# scales and transformed graph innovations fixed for the entire trajectory.
# The metric uses training counts, not the coefficients being moved.
.agls_flow_setup <- function(y,X,Q,layout,sd,ce,pool,beta,B,L,alpha,gamma,b=0,precision=NULL,weights=NULL,transpose=FALSE) {
  n <- nrow(y); k <- ncol(y); p <- ncol(Q)+1L
  base <- cbind(1,Q)
  path <- beta[-1L]
  v <- c(exp(pool$log_global),sqrt(pool$calendar_variance))
  mu <- c(pool$mean,pool$calendar_mean)
  w <- y+.5
  if(b>0){
    w <- w / (1 + sweep(w,2L,diag(precision)/b^2,"/"))
    tilt <- sweep(w,2L,diag(precision)/b,"/")
  } else tilt <- 0
  if (!is.null(weights)) w <- weights
  # Columns in each receiver block are intercept, calendar, B and L.
  end <- cumsum(p+2L*lengths(layout$by_target))
  ib <- layout$static+p*layout$target
  il <- layout$dynamic+p*layout$target
  ia <- as.vector(outer(1:p,c(0L,head(end,-1L)),"+"))
  d <- tail(end,1)
  U <- inv <- numeric(d)
  U[ia] <- rbind(alpha,gamma)-mu
  U[ib] <- B; U[il] <- L
  inv[ia] <- rep(1/v^2,k); inv[ib] <- 1/sd^2; inv[il] <- 1/(ce*sd)^2
  blocks <- vector("list",k)
  for(j in seq_len(k)){
    z <- X[,layout$cols[[j]],drop=FALSE]
    D <- cbind(base,z,z*path)
    ix <- (end[j]-ncol(D))+seq_len(ncol(D))
    J <- if (transpose) t(D) %*% (D*w[,j]) else crossprod(D,D*w[,j])
    diag(J) <- diag(J) + inv[ix]
    sc <- 1/sqrt(diag(J))
    T <- tryCatch(sc*.agls_chol_sqrt(J*tcrossprod(sc)),error=function(e)NULL)
    if(is.null(T)) return(NULL)
    blocks[[j]] <- list(T=T,ix=ix,Z=z)
  }
  list(ib=ib,il=il,ia=ia,d=d,p=p,inv=inv,U=U,tilt=tilt,blocks=blocks,base=base)
}

.agls_chol_sqrt <- function(J) backsolve(chol(J),diag(ncol(J)))

.agls_flow <- function(y,X,Q,layout,sd,ce,pool,beta,B,L,alpha,gamma,off,H,ref,
                       field,f,b,precision,discount,eps,nsteps,
                       h=numeric(nrow(y)),common=0,momentum=NULL,check=FALSE,
                       collapse=FALSE,anchor=NULL,time_ar=NULL,
                       graph_product=NULL,transpose=FALSE){
  if (collapse && !is.null(time_ar)) stop("The marginal HMC move assumes independent times.")
  guide <- beta
  weights <- NULL
  if (collapse) {
    n <- nrow(y); k <- ncol(y)
    # Hold z and noisy path observations fixed. The latter provide a
    # metric independent of the coefficients and path being updated.
    # Their Gaussian density is also in the integral below.
    if (is.null(anchor)) {
      ii <- unique(round(seq(1,n,length.out=min(n,ceiling(sqrt(n))))))
      anchor <- list(i=ii,z=beta[ii+1L]+rnorm(length(ii),sd=.35),prec=1/.35^2)
    }
    guide[-1L] <- approx(anchor$i,anchor$z,seq_len(n),rule=2)$y
    aux <- av <- numeric(n)
    aux[anchor$i] <- anchor$prec
    av[anchor$i] <- anchor$z
    z0 <- off+H*beta[-1L]+common*h+b*f
    u <- rowSums(precision)
    denom <- b*b+common^2*sum(u)
    P <- (precision-(common^2/denom)*tcrossprod(u))/b^2
    weights <- matrix(rep(diag(P),each=n),n,k)
    if(any(!is.finite(weights)) || any(weights<=0))return(list(acc=0,accept=FALSE))
  }
  a <- .agls_flow_setup(y,X,Q,layout,sd,ce,pool,guide,B,L,alpha,gamma,b,precision,weights,transpose)
  if(is.null(a))return(list(acc=0,accept=FALSE))
  k <- ncol(y); n <- nrow(y); path <- beta[-1L]
  eta <- off+H*path+field; rates <- exp(eta)
  lp <- .agls_log_ref(beta, ref)
  # Integrate the shared direction in the working diagonal metric.
  # Along every move h' = h - M shift. The innovations in f absorb
  # only the residual. This triangular change of variables has determinant one.
  adapt <- !collapse && common>0
  if(adapt){
    v <- (y+.5)*(1-b*a$tilt)
    M <- common*v/(1+common^2*rowSums(v))
    # Correct the block metric along common temporal directions. U
    # projects the rank-one-per-date information reduction onto a fixed
    # basis, so the extra factor has small rank even for long time series.
    # It depends only on the data, path and scales held fixed in this move.
    T0 <- cbind(a$base,rowMeans(X),path,path*rowMeans(X))
    U0 <- qr(T0)
    D0 <- qr.Q(U0)[,seq_len(U0$rank),drop=FALSE]
    U <- matrix(0,ncol(D0),a$d)
    wt <- sqrt(v*M*common)
    for (j in seq_len(k)) {
      z <- a$blocks[[j]]
      D <- cbind(a$base,z$Z,z$Z*path)
      U[,z$ix] <- (if (transpose) t(D0*wt[,j]) %*% D else crossprod(D0*wt[,j],D)) %*% z$T
    }
    # (I-U'U)^(-1/2) = I+U' V diag(1/(r(1+r))) V' U.
    ee <- eigen(tcrossprod(U),symmetric=TRUE)
    rr <- sqrt(pmax(.07,1-ee$values))
    low <- crossprod(ee$vectors,U)/sqrt(rr*(1+rr))
    transform <- function(x)x+c(crossprod(low,low%*%x))

  }
  eval_state <- function(q,init=FALSE){
    hp <- h
    if(init) {
      du <- q; op <- off; Hp <- H; rp <- ref; change <- 0; fp <- f
    } else {
      if(adapt)q <- transform(q)
      du <- numeric(a$d)
      for(z in a$blocks)du[z$ix] <- z$T%*%q[z$ix]
      op <- off + a$base %*% matrix(du[a$ia],a$p,k) + .agls_product(X,du[a$ib],layout)
      Hp <- H + .agls_product(X,du[a$il],layout)
      if (!collapse) {
        shift <- op-off+(Hp-H)*path
        if(common>0) {
          dh <- rowSums(M*shift)
          hp <- h-dh
          shift <- shift-common*dh
        }
        fp <- if(b>0) f-a$tilt*shift else f
        change <- if(b>0) shift*(1-b*a$tilt) else shift
        if(!all(is.finite(change)))return(NULL)
      }
      rp <- tryCatch(.agls_ref_path(y,Hp,op,discount,TRUE),error=function(e)NULL)
      if(is.null(rp))return(NULL)
    }
    if (collapse) {
      # Integrate the full scalar trajectory given z. Conditional on z,
      # the count likelihood is constant and (h,f) are Gaussian.
      E <- z0-op
      PH <- Hp%*%P
      J <- rowSums(Hp*PH)
      if(!all(is.finite(J)) || any(J<0))return(NULL)
      s <- .agls_smooth_moments(J+aux,rowSums(E*PH)+av*aux,rp$W)
      m <- s$mean[-1L]
      E <- E-Hp*m
      PE <- E%*%P
      obj <- -.5*(sum(E*PE)+sum(aux*(av-m)^2)+s$mean[1]^2+
             sum(diff(s$mean)^2/rp$W)+s$logdet) -
             sum(du*(a$U+.5*du)*a$inv)
      if (!is.null(rp$penalty)) obj <- obj + rp$penalty
      if(!is.finite(obj))return(NULL)
      # Fisher identity. The variance and adjacent-state covariance
      # enter the expected squared innovations and d log p / d H.
      gr <- .agls_dynamics_score(y,Hp,op,s$step2,discount,rp)
      go <- PE+gr$off
      gl <- PE*m-PH*s$var[-1L]+gr$H
      W <- NA_real_
    } else {
      W <- .agls_log_ref(beta, rp)
      obj <- W-lp+sum(y*change-rates*expm1(change))-sum(du*(a$U+.5*du)*a$inv)
      g <- y-rates*exp(change)
      if(b>0){
        Fp <- if (is.null(graph_product)) fp %*% precision else graph_product(fp)
        if(!is.null(time_ar)) Fp <- .agls_ar_prec(Fp,time_ar)
        obj <- obj-.5*sum((fp-f)*(Fp+fQ))
        g <- g*(1-b*a$tilt)+a$tilt*Fp
      }
      if(common>0){
        hgrad <- if(is.null(time_ar)) hp else .agls_ar_prec(hp,time_ar)
        obj <- obj - .5*sum((hp-h)*(hgrad+hbase))
        g <- g+M*(hgrad-common*rowSums(g))
      }
      if(!is.finite(obj))return(NULL)
      gr <- .agls_dynamics_score(y,Hp,op,diff(beta)^2,discount,rp)
      go <- g+gr$off; gl <- g*path+gr$H
    }
    grad <- -(a$U+du)*a$inv
    grad[a$ia] <- grad[a$ia]+c(crossprod(a$base,go))
    for(j in seq_len(k)){
      z <- a$blocks[[j]]
      u <- layout$by_target[[j]]
      grad[a$ib[u]] <- grad[a$ib[u]] + c(crossprod(z$Z,go[,j]))
      grad[a$il[u]] <- grad[a$il[u]] + c(crossprod(z$Z,gl[,j]))
      grad[z$ix] <- crossprod(z$T,grad[z$ix])
    }
    if(adapt)grad <- transform(grad)
    list(logp=obj,g=grad,du=du,off=op,H=Hp,ref=rp,lp=W,
         f=if (!collapse) fp,h=hp,s=if(collapse)s)
  }
  if(!collapse && b>0) {
    fQ <- if (is.null(graph_product)) f %*% precision else graph_product(f)
    if(!is.null(time_ar)) fQ <- .agls_ar_prec(fQ,time_ar)
  }
  if(adapt) hbase <- if(is.null(time_ar)) h else .agls_ar_prec(h,time_ar)
  if (!is.list(discount) || is.null(ref)) ref <- .agls_ref_path(y,H,off,discount,TRUE)
  q <- numeric(a$d)
  state <- eval_state(q,TRUE)
  if(is.null(state))return(list(acc=0,accept=FALSE))
  if(check)return(list(init=state,fun=eval_state,setup=a))
  initial <- state$logp
  r <- if(is.null(momentum))rnorm(a$d) else momentum
  K0 <- sum(r^2)*.5
  for(i in seq_len(nsteps)){
    r <- r + (.5*eps)*state$g
    q <- q+eps*r
    state <- eval_state(q)
    if(is.null(state))return(list(acc=0,accept=FALSE))
    r <- r + (.5*eps)*state$g
  }
  ratio <- state$logp - initial + K0 - .5*sum(r^2)
  if(!is.finite(ratio))return(list(acc=0,accept=FALSE))
  if(collapse){
    s <- state$s
    beta <- .agls_sample_moments(s$mean,s$gain,s$noise,s$var[n+1L])
    E <- z0 - state$off - state$H * beta[-1L]
    state$h <- (common/denom)*c(E%*%u) + rnorm(n,sd=b/sqrt(denom))
    state$f <- (E-common*state$h)/b
    state$lp <- .agls_log_ref(beta, state$ref)
  }
  state$beta <- beta
  du <- state$du
  da <- matrix(du[a$ia],a$p,k)
  state$ref$mean_path <- NULL
  c(list(acc=exp(min(0,ratio)),accept=ratio> -rexp(1),ratio=ratio,
     alpha=alpha+da[1,],gamma=gamma+da[-1,,drop=FALSE],
     B=B+du[a$ib],L=L+du[a$il],momentum=-r),state)
}
