# Conditional moves in lag directions that the joint update can barely change.
# Use only training X to identify pairs with variance inflation above ten.
.agls_contrasts <- function(X, layout) {
  pairs <- lapply(layout$by_target,function(ids){
    if(length(ids)<2L)return(NULL)
    Z <- X[,layout$predictor[ids],drop=FALSE]
    C <- crossprod(Z)/(nrow(X)-1L)
    ij <- which(upper.tri(C)&C^2>.9,arr.ind=TRUE)
    if(!nrow(ij))return(NULL)
    data.frame(i=ids[ij[,1]],j=ids[ij[,2]],sign=sign(C[ij]),
               weight=1/pmax(1e-5,1-C[ij]^2))
  })
  Filter(Negate(is.null),pairs)
}

.agls_contrast_move <- function(pairs,X,layout,y,field,off,H,B,L,beta,ref,discount,sd,ce) {
  # Choose one training-design contrast per eligible receiver. Hold the sum
  # fixed. The remaining two-dimensional Gaussian prior is independent in
  # static and dynamic coordinates. A Metropolis step includes the actual
  # Poisson likelihood. A second step accounts for the reference path.
  if (length(pairs) > 24L) pairs <- pairs[sample.int(length(pairs), 24L)]
  sel <- do.call(rbind,lapply(pairs,function(z)z[sample.int(nrow(z),1L,prob=z$weight),]))
  a <- sel$i; b <- sel$j; sign <- sel$sign
  targets <- layout$target[a]
  p <- length(a)
  s <- 1/sqrt(1/sd[a]^2+1/sd[b]^2)
  Z <- X[,layout$predictor[a],drop=FALSE]-sweep(X[,layout$predictor[b],drop=FALSE],2L,sign,"*")
  # Hold B fixed on one set of moves and L fixed on the other.
  static <- runif(1)<.5
  A <- if(static)B else L/ce
  D <- if(static)Z else Z*(ce*beta[-1])
  b0 <- s^2*(A[a]/sd[a]^2-sign*A[b]/sd[b]^2)
  baseline <- (field+off+H*beta[-1])[,targets,drop=FALSE]-sweep(D,2L,b0,"*")
  cand <- .agls_regMoves(lapply(seq_len(p),function(i)D[,i,drop=FALSE]),
                         y[,targets,drop=FALSE],baseline,s,b0,Inf,.98)
  step <- cand$b-b0
  lp <- .agls_log_ref(beta, ref)
  moved <- 0L
  for(i in sample.int(p)){
    if(step[i]==0)next
    j <- targets[i]
    op <- off; Hp <- H
    if(static)op[,j] <- off[,j]+Z[,i]*step[i] else Hp[,j] <- H[,j]+Z[,i]*(ce*step[i])
    rp <- .agls_ref_path(y,Hp,op,discount)
    lr <- .agls_log_ref(beta, rp)
    if(is.finite(lr)&&lr-lp > -rexp(1)){
      A[a[i]] <- A[a[i]]+step[i]
      A[b[i]] <- A[b[i]]-sign[i]*step[i]
      off <- op; H <- Hp; ref <- rp; lp <- lr
      moved <- moved+1L
    }
  }
  if(static)B<-A else L<-A*ce
  list(B=B,L=L,off=off,H=H,ref=ref,lp=lp,acc=moved/p,static=static)
}
