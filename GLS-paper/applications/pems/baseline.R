# PeMS specialization of chicago-crime/formal/baseline.R. Intercepts and Fourier
# slopes vary by detector. Only the coefficient on recent is shared.
pems_sampler <- function(Y, Q0, tr, recent, pairs, dest) {
  force(dest)
  k <- ncol(Y)
  U <- cbind(1, Q0[tr,])
  d <- ncol(U)
  R <- recent[tr,]
  prior <- c(log(mean(Y[tr,])), rep(0, d-1))
  precision <- 1 / c(3, rep(1,d-1))^2
  slab <- 0.5
  groups <- split(seq_len(nrow(pairs)), factor(pairs$target, levels=seq_len(k)))
  # Rebind the call path in a private environment, including Windows workers.
  ns <- asNamespace("bdynets")
  env <- new.env(parent=ns)
  for (key in c("gls_fit_general","fit_general_gls","fit_general_chains_psock",
                "fit_general_chain","predict_general_gls",".gls_general_prediction_design")) {
    f <- get(key, ns)
    environment(f) <- env
    env[[key]] <- f
  }
  env$baseline_general <- function(alpha, gamma, Q) {
    # Q's last column indexes the corresponding row of the detector-specific history.
    stopifnot(ncol(Q)==d, all(gamma[,d]==gamma[1,d]))
    bdynets:::baseline_general(alpha,gamma[,-d,drop=FALSE],Q[,-d,drop=FALSE]) +
      recent[Q[,d],,drop=FALSE] * gamma[1,d]
  }
  # Eliminate each detector's coefficients from the Gaussian precision by a
  # Schur complement. Only the shared (d+1)-dimensional system is dense.
  # At initialization we solve for ridge means, including temporary loadings.
  # During sampling L is fixed and we draw from the full joint conditional
  # before applying the MH correction for the reference covariance.
  regression <- function(X,pairs,target,omega,prec,prior_var,path=NULL,season_prec=rep(16,d-1L)) {
    initialize <- !is.null(path)
    P <- diag(c(precision,1))
    h <- c(precision*prior,0)
    parts <- vector("list",k)
    for (i in seq_len(k)) {
      j <- groups[[i]]
      Z <- X[,pairs$source[j],drop=FALSE]
      V <- cbind(U,Z)
      penalty <- c(prec[i],season_prec,1/prior_var[j])
      if (initialize) {
        V <- cbind(V,Z*path)
        penalty <- c(penalty,rep(1600,length(j)))
      }
      A <- cbind(U,R[,i])
      w <- omega[,i]
      T <- chol(crossprod(V,w*V)+diag(penalty))
      C <- forwardsolve(t(T),crossprod(V,w*A))
      y <- forwardsolve(t(T),crossprod(V,w*target[,i]))
      P <- P+crossprod(A,w*A)-crossprod(C)
      h <- h+crossprod(A,w*target[,i])-crossprod(C,y)
      parts[[i]] <- list(T=T,C=C,y=y,V=V)
    }
    v <- if (initialize) c(solve(P,h)) else
      bdynets:::.gls_pcn_precision(P,h,numeric(d+1L),1)
    a <- matrix(0,k,d)
    L <- B <- numeric(nrow(pairs))
    off <- c(U%*%v[1:d])+R*v[d+1]
    if (initialize) {
      err <- target-c(U%*%v[1:d])-v[d+1]*R
      H <- matrix(0,nrow(target),k)
    }
    for (i in seq_len(k)) {
      f <- parts[[i]]
      j <- groups[[i]]
      rhs <- f$y-f$C%*%v
      if (!initialize) rhs <- rhs+rnorm(nrow(f$T))
      u <- backsolve(f$T,rhs)
      a[i,] <- v[1:d]+u[1:d]
      B[j] <- u[d+seq_along(j)]
      if (initialize) {
        Z <- f$V[,d+seq_along(j),drop=FALSE]
        L[j] <- u[d+length(j)+seq_along(j)]
        err[,i] <- err[,i]-U%*%u[1:d]-Z%*%B[j]
        H[,i] <- Z%*%L[j]
      } else off[,i] <- off[,i]+f$V%*%u
    }
    fit <- list(alpha=a[,1],gamma=a[,-1,drop=FALSE],B=B,b=v[1:d],rho=v[d+1],offset=off)
    if (initialize) fit <- c(fit,list(L=L,err=err,H=H))
    fit
  }
  env$.gls_general_start <- function(Y,X,pairs,L,cfg) {
    stopifnot(nrow(Y)==nrow(U),ncol(Y)==k)
    # Alternating ridge on training log counts. The first factor direction is
    # the leading residual singular vector. Leave independent jitter by chain.
    w <- pmax(Y,1)
    path <- numeric(nrow(Y))
    for (s in seq_len(25L)) {
      fit <- regression(X,pairs,log(w),w,rep(4,k),rep(.01,nrow(pairs)),path)
      path <- if (s==1L) svd(fit$err*sqrt(w),nu=1,nv=0)$u[,1] else
        rowSums(fit$H*fit$err*w)/(1+rowSums(fit$H^2*w))
      if (!is.finite(sd(path)) || sd(path)<1e-12) break
      path <- c(scale(path))
    }
    e <- new.env(parent=emptyenv())
    e$b <- fit$b
    e$z <- matrix(0,k,1L)
    e$g <- log(slab)
    e$rho <- fit$rho
    e$trace <- matrix(0,cfg$n_iter,2*d+2L,
      dimnames=list(NULL,c("level",colnames(Q0),"rho","sd_level","joint_accepted",paste0("sd_",colnames(Q0)))))
    list(alpha=fit$alpha,B=fit$B,L=fit$L+L,
         gamma=cbind(fit$gamma,fit$rho),state=e)
  }
  env$update_general_targets_with_reference <- function(ystar,X,Q,Y,beta,omega,pairs,
      prior_var,means,current,discount,ref,pcn_step,cfg,ids,H,offset) {
    chain <- parent.frame()
    e <- chain$extension
    draw <- bdynets:::.gls_pcn_precision
    accept <- bdynets:::accept_reference
    a <- cbind(current$alpha,current$gamma[,-d,drop=FALSE])
    dev <- sweep(a,2,e$b,"-")
    season_prec <- rgamma(d-1L,2+k/2,rate=1/16+colSums(dev[,-1,drop=FALSE]^2)/2)

    # Regularized global-local prior for the detector intercept deviations.
    z <- e$z
    g <- e$g
    loglik <- function(z,g) {
      h <- exp(-2*z)*exp(-2*g) + 1/slab^2
      .5*(log(h)-dev[,1]^2*h)
    }
    logprior <- function(x) x-log1p(exp(2*x))
    for (step in 1:2) {
      zz <- z+rnorm(k,0,1.05)
      take <- log(runif(k)) < loglik(zz,g)-loglik(z,g)+logprior(zz)-logprior(z)
      z[take] <- zz[take]
      gg <- g+rnorm(1,0,1.6/sqrt(k))
      if (log(runif(1)) < sum(loglik(z,gg)-loglik(z,g))+logprior(gg-log(slab))-logprior(g-log(slab)))
        g <- gg
    }
    e$z <- z
    e$g <- g
    prec <- exp(-2*z)*exp(-2*g) + 1/slab^2

    joint <- regression(X,pairs,ystar-H[,,1]*c(beta),omega,prec,prior_var,season_prec=season_prec)
    ac <- accept(Y,H,joint$offset,beta,discount,ref,cfg)
    if (ac$accepted) {
      a[,1] <- joint$alpha
      a[,-1] <- joint$gamma
      current$B <- joint$B
      offset <- joint$offset
      ref <- ac$ref
      e$b <- joint$b
      e$rho <- joint$rho
      e$trace[chain$iter,"joint_accepted"] <- e$trace[chain$iter,"joint_accepted"]+1
    }
    # Only detector proposals tune the detector pCN step during warmup.
    n <- 0L
    blocks <- split(seq_len(k),ceiling(seq_len(k)/cfg$static_target_block_size))
    # Conditional detector updates use the same lag design as vanilla GLS.
    B <- current$B
    L <- current$L
    H2 <- H
    off <- offset
    cand <- a
    fixed <- R*e$rho
    yadj <- ystar-fixed
    for (i in seq_len(k)) {
      j <- groups[[i]]
      V <- X[,pairs$source[j],drop=FALSE]
      D <- cbind(U,V,V*c(beta))
      w <- omega[,i]
      prec0 <- c(prec[i],season_prec,1/prior_var[j],1/(cfg$dynamic_loading_scale^2*prior_var[j]))
      rhs <- crossprod(D,w*yadj[,i])
      rhs[1:d] <- rhs[1:d]+prec0[1:d]*e$b
      b <- draw(crossprod(D,D*w)+diag(prec0),rhs,c(a[i,],B[j],L[j,1]),pcn_step)
      cand[i,] <- b[1:d]
      B[j] <- b[d+seq_along(j)]
      L[j,1] <- b[d+length(j)+seq_along(j)]
      off[,i] <- fixed[,i]+U%*%cand[i,]+V%*%B[j]
      H2[,i,1] <- V%*%L[j,1]
    }
    for (idx in blocks) {
      hc <- H
      oc <- offset
      hc[,idx,1] <- H2[,idx,1]
      oc[,idx] <- off[,idx]
      ac <- accept(Y,hc,oc,beta,discount,ref,cfg)
      if (ac$accepted) {
        j <- unlist(groups[idx],use.names=FALSE)
        n <- n+1L
        H <- hc
        offset <- oc
        ref <- ac$ref
        a[idx,] <- cand[idx,]
        current$B[j] <- B[j]
        current$L[j,1] <- L[j,1]
      }
    }
    current$alpha <- a[,1]
    current$gamma <- cbind(a[,-1,drop=FALSE],e$rho)
    it <- chain$iter
    if (it%%100==0 || it==1L || it==cfg$n_iter) {
      stopifnot(max(abs(offset-env$baseline_general(current$alpha,current$gamma,Q)-
                        bdynets:::static_network(X,pairs,current$B,k=k)))<1e-7,
                max(abs(H[,,1]-bdynets:::static_network(X,pairs,current$L[,1],k=k)))<1e-7)
    }
    e$trace[it,d+3L+seq_len(d-1L)] <- 1/sqrt(season_prec)
    e$trace[it,seq_len(d+2L)] <- c(e$b,e$rho,sd(a[,1]))
    if (it==cfg$n_iter && chain$ss==cfg$state_block_substeps)
      bdynets::bdynets_atomic_write(file.path(dest,paste0("trace-",chain$chain_id,".rds")),
                                    function(path) saveRDS(e$trace,path))
    c(current,list(reference=ref,accepted=n,proposed=length(blocks),H=H,offset=offset))
  }
  env
}
