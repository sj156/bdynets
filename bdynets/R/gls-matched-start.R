# Training-only search for a warm start in the rank-one working model.
# Alternating ridge regression and scalar smoothing do not enter the target.
# Score every candidate with a Gaussian path integral, including its log determinant.
.agls_training_start <- function(y,X,Q,history,layout,ce,grid,random,id,projected_scale=NULL,innovation_reference=NULL,
                                 common_loading_penalty=0) {
  n <- nrow(y); k <- ncol(y); p <- ncol(Q); m <- layout$m
  transpose <- .agls_transpose_gram()
  use <- !is.null(history)
  if (!use) history <- matrix(0,n,k)
  Z <- lapply(layout$by_target,function(ix) X[,layout$predictor[ix],drop=FALSE])
  a <- .agls_baseline_start(y,Q,if(use) history)
  base <- sweep(Q%*%a$gamma,2,a$alpha,"+") + a$slope*history
  Y <- log(y+.5)
  w <- exp(pmin(20,base))
  # A regularized quadratic start, in log-rate coordinates.
  w <- sqrt(w * (y+.5))
  N <- cbind(1,Q)
  design <- function(v) {
    listB <- vector("list",k)
    j0 <- 1; g0 <- 0
    for(j in seq_len(k)) {
      x <- Z[[j]]
      M <- cbind(N,x,x*v)
      r <- c(.1,rep(1,p),rep(25,ncol(x)),rep(25/ce^2,ncol(x)))
      Xt <- M*w[,j]
      P <- (if (transpose) t(Xt) %*% M else crossprod(Xt,M)) + diag(r)
      G <- crossprod(Xt,cbind(Y[,j],history[,j]))
      # A small loading SD can put otherwise regular equations on
      # widely different scales. Retry in unit-diagonal coordinates.
      D <- tryCatch(solve(P, G), error = function(e) {
        sc <- 1/sqrt(diag(P))
        sc * solve(P * tcrossprod(sc), sc * G)
      })
      S <- history[,j]-M%*%D[,2]
      j0 <- j0+sum(S*w[,j]*history[,j])
      g0 <- g0+sum(S*w[,j]*Y[,j])
      listB[[j]] <- list(D=D,r=r)
    }
    slope <- g0/j0
    B <- L <- numeric(m); A <- matrix(0,p+1L,k)
    H <- off <- matrix(0,n,k)
    pen <- slope^2
    for(j in seq_len(k)){
      ix <- layout$by_target[[j]]
      b <- listB[[j]]$D%*%c(1,-slope)
      pen <- pen+sum(listB[[j]]$r*b^2)
      A[,j] <- b[seq_len(p+1L)]
      B[ix] <- b[p+1L+seq_along(ix)]
      L[ix] <- tail(b,length(ix))
      off[,j] <- N%*%A[,j]+Z[[j]]%*%B[ix]+slope*history[,j]
      H[,j] <- Z[[j]]%*%L[ix]
    }
    list(B=B,L=L,alpha=A[1,],gamma=A[-1,,drop=FALSE],slope=slope,
         pen=pen,H=H,off=off)
  }
  start <- design(numeric(n))
  res <- Y-start$off
  if(random){
    extra <- max(0,mean(res^2-1/w))
    w <- 1/(1/w+extra)
    start <- design(numeric(n))
    res <- Y-start$off
  }
  # Randomized, low-frequency and residual-driven candidate paths.
  u <- matrix(0,n,m)
  for(j in seq_len(k))u[,layout$by_target[[j]]] <- Z[[j]]*(res[,j]*sqrt(w[,j]))
  sm <- function(x) {
    y <- apply(x,2L,cumsum)
    h <- max(1L,round(sqrt(n)/2)); a <- seq_len(n)
    (y[pmin(n,a+h),,drop=FALSE]-y[pmax(1L,a-h),,drop=FALSE])/pmax(1,pmin(n,a+h)-pmax(1L,a-h))
  }
  s <- sm(u)
  # Restrict the dimension of this initialization problem on large graphs.
  if(ncol(s)>96L)s <- s%*%matrix(rnorm(48L*m),m,48L)/sqrt(m)
  dirs <- svd(s,nu=min(3L,ncol(s)),nv=0L)$u
  candidates <- cbind(dirs,.agls_start_path(X,y,id)[-1],seq(-1,1,length.out=n),
                      cos(outer((seq_len(n)-.5)/n, pi*seq_len(5))),
                      replicate(6L,cumsum(rnorm(n))))
  adjust <- function(v)as.numeric(v-mean(v))/max(.Machine$double.eps,sd(v))
  scores <- rep(-Inf,ncol(candidates))
  best <- NULL
  extra <- if(random)extra else 0
  Y0 <- Y; w0 <- w
  for(i in seq_len(ncol(candidates))){
    v <- adjust(candidates[,i])
    w <- w0; Y <- Y0
    for(iter in 1:40){
      f <- design(v)
      if(any(!is.finite(f$off))||max(abs(f$off))>30||max(abs(f$H))>10)break
      rp <- .agls_ref_path(y,f$H,f$off,.agls_dynamics(min(grid),projected_scale,innovation_reference,common_loading_penalty))
      W <- rp$W
      H <- f$H
      eta <- f$off+H*v
      if(max(abs(eta))>30)break
      mu <- exp(eta)
      w <- mu/(1+extra*mu)
      Y <- eta + pmin(2,pmax(-2,y/mu-1))
      info <- rowSums(w*H*H)
      lin <- rowSums(w*H*(Y-f$off))
      r <- .agls_smooth_start(info,lin,W)
      new <- r$beta[-1L]
      mu <- exp(f$off+H*new)
      dev <- if(extra==0)sum(y*log(mu)-mu) else
        sum(y*log(mu)-(y+1/extra)*log1p(extra*mu))
      score <- dev-.5*(f$pen+sum(diff(r$beta)^2/W)+r$beta[1]^2+r$logdet)
      if (!is.null(projected_scale)) score <- score+rp$penalty
      if(is.finite(score)&&score>scores[i]){
        if(score>max(scores)) best <- c(f,list(beta=r$beta,index=which.min(grid)))
        scores[i] <- score
      }
      if (!all(is.finite(new)) || sd(new)<1e-9 || (iter>4L && isTRUE(abs(cor(v,new))>1-1e-6))) break
      v <- adjust(new)
    }
  }
  if(is.null(best))return(NULL)
  best$scores <- scores
  best
}

.agls_smooth_start <- function(info,lin,W){
  n <- length(info); u <- g <- numeric(n)
  J <- 1; h <- 0; ld <- 0
  for(t in seq_len(n)){
    g[t] <- 1/(1+W[t]*J)
    u[t] <- h*W[t]*g[t]
    ld <- ld-log(g[t])
    J <- J*g[t]+info[t]; h <- h*g[t]+lin[t]
  }
  b <- numeric(n+1L); b[n+1L] <- h/J
  for(t in n:1)b[t] <- u[t]+g[t]*b[t+1L]
  list(beta=b,logdet=ld+log(J))
}
