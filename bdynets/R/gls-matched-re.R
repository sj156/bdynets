# Sets of receivers conditionally independent in the standardized Gaussian
# field, based on the nonzero pattern of the precision (not the covariance).
.agls_re_blocks <- function(precision) {
  k <- ncol(precision)
  stopifnot(nrow(precision)==k, k>0, isSymmetric(unname(precision)), all(diag(precision)>0))
  nbr <- lapply(seq_len(k), function(j) which(precision[, j] != 0))
  if (k<=30L) {
    groups <- as.list(seq_len(k))
  } else {
    color <- integer(k)
    for (j in order(lengths(nbr),decreasing=TRUE)) {
      used <- color[nbr[[j]]]
      color[j] <- which(!seq_len(max(used)+1L) %in% used)[1L]
    }
    groups <- split(seq_len(k),color)
  }
  list(groups=groups,nbr=nbr)
}

# At fixed z=off+H*beta+sigma*sqrt(omega)*h+b*f, the Poisson factor
# cancels, and f is determined by the regression, z and the shared h.
# For an increment d=b*u in prior-centered coefficient coordinates the
# field changes by -D*u.  The Gaussian conditional for u has precision
# P_jj*D'D+diag((b/scale)^2) and score D'(f P[,j])-b*c/scale^2.
# Rescaling its Cholesky system controls shrinkage-induced ill-conditioning.
.agls_re_increment <- function(D, centered, scale, b, fj, pjj) {
  prior <- (b/scale)^2
  J <- crossprod(D)*pjj
  diag(J) <- diag(J)+prior
  r <- 1/sqrt(diag(J))
  R <- tryCatch(chol(J*tcrossprod(r)),error=function(e)NULL)
  # A failed factorization only depends on fixed conditioning variables.
  if (is.null(R)) return(numeric(length(scale)))
  score <- c(crossprod(D,fj)) - (b/scale)*(centered/scale)
  b*r*backsolve(R, rnorm(length(scale))+backsolve(R,r*score,transpose=TRUE))
}

.agls_re_regression <- function(y, X, Q, layout, regression, pool, sd, ce, alpha,
                                gamma, B, L, calendar, off, H, beta, f, b,
                                precision, re_blocks, ref, discount, time_ar=NULL) {
  k <- ncol(y)
  p <- ncol(Q)
  cal <- 1L+seq_len(p)
  prefix <- 1L+p
  scales <- c(exp(pool$log_global),sqrt(pool$calendar_variance))
  path <- beta[-1L]
  lp <- .agls_log_ref(beta, ref)
  acc <- 0
  if (b>0) for (ix in re_blocks$groups) {
    op <- off
    Hp <- H
    dp <- matrix(0,prefix,length(ix))
    db <- dl <- numeric(length(B))
    for (j0 in seq_along(ix)) {
      j <- ix[j0]
      m <- layout$by_target[[j]]
      nc <- length(m)
      v <- sd[m]
      D <- regression[[j]]
      cen <- c(alpha[j]-pool$mean,gamma[,j]-pool$calendar_mean,B[m],L[m]/ce)
      nbr <- re_blocks$nbr[[j]]
      corr <- f[,nbr,drop=FALSE] %*% precision[nbr,j]
      # Whiten both the design and the conditional score. Keep the
      # untransformed design for the compensating field displacement.
      design <- D
      if(!is.null(time_ar)) {
        design <- .agls_ar_whiten(D,time_ar)
        corr <- .agls_ar_whiten(corr,time_ar)
      }
      delta <- .agls_re_increment(design,cen,c(scales,v,v),b,corr,precision[j,j])
      dp[,j0] <- delta[seq_len(prefix)]
      ids <- prefix+seq_len(nc)
      db[m] <- delta[ids]
      dl[m] <- ce * delta[ids+nc]
      Z <- D[,ids,drop=FALSE]
      op[,j] <- off[,j]+delta[1L]+c(Z %*% db[m])
      Hp[,j] <- H[,j]+c(Z %*% dl[m])
    }
    dcal <- Q %*% dp[cal,,drop=FALSE]
    op[,ix] <- op[,ix,drop=FALSE]+dcal
    rp <- .agls_ref_path(y,Hp,op,discount)
    lp1 <- .agls_log_ref(beta, rp)
    # The proposal is a full conditional excluding the reference path.
    # The Jacobian for replacing f with z is constant at fixed b.
    if (is.finite(lp1) && lp1-lp > -rexp(1)) {
      change <- op[,ix,drop=FALSE]-off[,ix,drop=FALSE] +
                (Hp[,ix,drop=FALSE]-H[,ix,drop=FALSE])*path
      f[,ix] <- f[,ix,drop=FALSE]-change/b
      alpha[ix] <- alpha[ix]+dp[1L,]
      gamma[,ix] <- gamma[,ix,drop=FALSE]+dp[cal,,drop=FALSE]
      B <- B+db
      L <- L+dl
      calendar[,ix] <- calendar[,ix,drop=FALSE]+dcal
      off <- op
      H <- Hp
      ref <- rp
      lp <- lp1
      acc <- acc+length(ix)/k
    }
  }
  list(alpha=alpha,gamma=gamma,B=B,L=L,calendar=calendar,
       off=off,H=H,f=f,ref=ref,lp=lp,acc=acc)
}
