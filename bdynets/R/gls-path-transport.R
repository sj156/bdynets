# At fixed H and W, the conditional model for the baseline, B and beta
# is log concave. A Gaussian working model with weights y+1/2 gives the
# block precision [A S'; S J]. Move along (du, -J^{-1} S du) so that
# beta + J^{-1} S u stays fixed. The Schur complement whitens this slice.
# This is a translation, with unit Jacobian. The guide uses no variable
# moved by the proposal. The final test uses the exact Poisson posterior.
.agls_path_transport <- function(y,X,Q,layout,sd,pool,beta,B,alpha,gamma,
                                 off,H,field,W,history,slope,eps,nsteps,
                                 momentum=NULL,check=FALSE) {
  n <- nrow(y); k <- ncol(y); m <- length(B)
  base <- cbind(1,Q)
  p <- ncol(base)
  d <- p*k+m+as.integer(!is.null(history))
  u <- c(rbind(alpha,gamma)-c(pool$mean,pool$calendar_mean),B,
         if (!is.null(history)) slope)
  prec <- c(rep(c(exp(-2*pool$log_global),1/pool$calendar_variance),k),
            1/sd^2,if(!is.null(history))1)
  A <- diag(prec,d)
  S <- matrix(0,n,d)
  w <- y+.5
  J <- rowSums(w*H^2)
  blocks <- vector("list",k)
  for(j in seq_len(k)){
    ix <- c((j-1L)*p+seq_len(p),p*k+layout$by_target[[j]],
            if(!is.null(history))d)
    D <- cbind(base,X[,layout$cols[[j]],drop=FALSE],
               if(!is.null(history))history[,j])
    A[ix,ix] <- A[ix,ix]+crossprod(D,D*w[,j])
    S[,ix] <- S[,ix]+D*(w[,j]*H[,j])
    blocks[[j]] <- list(ix=ix,D=D)
  }
  K <- vapply(seq_len(d),function(i)
    .agls_smooth_moments(J,S[,i],W)$mean,numeric(n+1L))
  G <- A-crossprod(S,K[-1L,,drop=FALSE])
  if(!all(is.finite(G)) || any(diag(G)<=0))return(NULL)
  sc <- 1/sqrt(diag(G))
  R <- tryCatch(chol(G*tcrossprod(sc)),error=function(e)NULL)
  if(is.null(R))return(NULL)
  rate <- exp(off+H*beta[-1L]+field)
  inc <- c(beta[1],diff(beta))
  inv <- 1/c(1,W)
  eval_state <- function(q){
    du <- sc*backsolve(R,q)
    db <- -c(K%*%du)
    op <- matrix(0,n,k)
    for(j in seq_len(k))op[,j] <- blocks[[j]]$D%*%du[blocks[[j]]$ix]
    change <- op+H*db[-1L]
    di <- c(db[1],diff(db))
    obj <- sum(y*change-rate*expm1(change))-
      sum(du*(u+.5*du)*prec)-sum(di*(inc+.5*di)*inv)
    if(!is.finite(obj))return(NULL)
    g <- y-rate*exp(change)
    a <- (inc+di)*inv
    gb <- c(0,rowSums(g*H))-a+c(a[-1L],0)
    grad <- -(u+du)*prec-c(crossprod(K,gb))
    for(j in seq_len(k)){
      z <- blocks[[j]]
      grad[z$ix] <- grad[z$ix]+c(crossprod(z$D,g[,j]))
    }
    list(logp=obj,grad=backsolve(R,sc*grad,transpose=TRUE),du=du,db=db,op=op)
  }
  if(check)return(list(fun=eval_state,K=K,G=G,A=A,S=S,J=J))
  q <- numeric(d)
  r <- if(is.null(momentum))rnorm(d) else momentum
  r0 <- r
  state <- eval_state(q)
  if(is.null(state))return(NULL)
  for(i in seq_len(nsteps)){
    r <- r+.5*eps*state$grad
    q <- q+eps*r
    state <- eval_state(q)
    if(is.null(state))return(NULL)
    r <- r+.5*eps*state$grad
  }
  ratio <- state$logp+.5*sum((r0-r)*(r0+r))
  if(!is.finite(ratio))return(NULL)
  da <- matrix(state$du[seq_len(p*k)],p,k)
  list(ratio=ratio,accept=ratio > -rexp(1),momentum=-r,
       alpha=alpha+da[1L,],gamma=gamma+da[-1L,,drop=FALSE],
       B=B+state$du[p*k+seq_len(m)],beta=beta+state$db,off=off+state$op,
       slope=if(is.null(history))slope else slope+state$du[d])
}
