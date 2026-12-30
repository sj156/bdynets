# A large single loading can pin the path through its reference variances.
# Select by squared loading, with a uniform component for small coefficients.
.agls_pick_weight <- function(L) {
  q <- L^2
  if (sum(q)==0) return(rep(1/length(L),length(L)))
  .1/length(L) + .9*q/sum(q)
}

# Coordinates are mean(beta[1:n]), standardized increments, and the
# lag coefficients. Rescale L[i] either at fixed average effect or at
# fixed B[i]/L[i]. The variance Jacobian cancels the RW normalization.
.agls_load_jump <- function(y,X,layout,field,B,L,beta,H,off,ref,discount,s,ce,
                            i,u,radial=FALSE) {
  r <- exp(u)
  mu <- mean(beta[-1L])
  Bp <- B
  Lp <- L
  Lp[i] <- L[i]*r
  Bp[i] <- if(radial) B[i]*r else B[i]+(L[i]-Lp[i])*mu
  prior <- function(b,l).agls_pair_density(.5*((b/s[i])^2+(l/(ce*s[i]))^2))
  lr <- prior(Bp[i],Lp[i])-prior(B[i],L[i])+(1+radial)*u+
          log(.agls_pick_weight(Lp)[i]/.agls_pick_weight(L)[i])
  if (!is.finite(lr))return(NULL)
  j <- layout$target[i]
  x <- X[,layout$predictor[i]]
  Hp <- H
  op <- off
  Hp[,j] <- H[,j]+x*(Lp[i]-L[i])
  op[,j] <- off[,j]+x*(Bp[i]-B[i])
  rp <- tryCatch(.agls_ref_path(y,Hp,op,discount),error=function(e)NULL)
  if(is.null(rp))return(NULL)
  lr <- lr + .agls_penalty(rp) - .agls_penalty(ref)
  bp <- c(0,cumsum(diff(beta)*sqrt(rp$W/ref$W)))
  bp <- bp+(mu-mean(bp[-1L]))
  eta <- off+H*beta[-1L]+field
  ep <- op+Hp*bp[-1L]+field
  lr <- lr + .5*(beta[1]^2-bp[1]^2)+sum(y*(ep-eta)-exp(ep)+exp(eta))
  if(!is.finite(lr))return(NULL)
  list(B=Bp,L=Lp,beta=bp,H=Hp,off=op,ref=rp,log_ratio=lr)
}
