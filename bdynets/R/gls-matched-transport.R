# Transport the intercepts while changing the history slope and intercept SD.
# Conditional on all other quantities the j-th intercept has log density
# Y_j*a - exp(a)*L_j - (a-m)^2/(2*s^2).  The mode and local scale are
# proposal coordinates only. Their approximation never replaces the target.
.agls_int_map <- function(Y, L, m, s) {
  # Newton solve in log intensity. Start from the observed marginal rate,
  # using half a count for the initializer if the observed count is zero.
  v <- s*s
  a <- log(pmax(Y, .5)) - log(L)
  for (i in 1:8) {
    z <- L * exp(a)
    step <- (m-a + v*(Y-z))/(1+v*z)
    a <- a + pmax(-3, pmin(3,step))
  }
  # log(q/s), q the approximate conditional SD.
  list(center = a, rel = -.5*log1p(v*L*exp(a)))
}

.agls_int_jump <- function(y, field, off, H, beta, ref, discount, pool, alpha,
                           history, slope, ds, da, dfield=0, dm=0) {
  s <- exp(pool$log_global)
  sp <- s + ds
  if (!is.finite(sp) || sp <= 0 || !is.finite(slope+da)) return(NULL)
  Y <- colSums(y)
  eta <- off + H * beta[-1L] + field
  r <- exp(sweep(eta, 2L, alpha, "-"))
  rp <- r * exp(history * da + dfield)
  old <- colSums(r)
  new <- colSums(rp)
  if (any(!is.finite(old + new)) || any(old <= 0 | new <= 0)) return(NULL)
  loc <- pool$mean
  a0 <- .agls_int_map(Y, old, loc, s)
  a1 <- .agls_int_map(Y, new, loc+dm, sp)
  lr <- a1$rel - a0$rel
  dev <- (alpha - a0$center)/s
  ap <- a1$center + sp * exp(lr) * dev
  if (any(!is.finite(ap))) return(NULL)
  delta <- sweep(history * da, 2L, ap-alpha, "+")
  op <- off + delta
  # The Gaussian normalizers cancel k*log(sp/s) from the intercept map.
  # The two hyperparameter proposals are additive and jointly symmetric.
  ratio <- sum(y*(delta+dfield) - exp(eta)*expm1(delta+dfield)) -
    dm * pool$prior_precision * (loc - pool$prior_mean + .5*dm) +
    sum(lr) + .5*sum(((alpha-loc)/s)^2 - ((ap-loc-dm)/sp)^2) -
    da*(slope+.5*da) - ds*(s+.5*ds)/.agls_alpha_sd^2
  if (!is.finite(ratio)) return(NULL)
  refp <- if (is.list(discount)) ref else .agls_ref_path(y, H, op, discount)
  ratio <- ratio + .agls_log_ref(beta, refp) - .agls_log_ref(beta, ref)
  if (!is.finite(ratio)) return(NULL)
  pool$mean <- loc+dm
  pool$log_global <- log(sp)
  pool$precision[] <- sp^-2
  list(pool=pool, alpha=ap, slope=slope+da, off=op, ref=refp, log_ratio=ratio)
}

.agls_sparse_transport <- function(y, field, off, H, beta, ref, discount, pool,
                                   alpha, history, slope) {
  # A training-only step scale based on the within-receiver information.
  # The two directions hedge against curvature in the scale/slope ridge.
  # Neither the direction nor the step variance depends on the current state.
  Y <- colSums(y)
  z <- colSums(history * y)/pmax(1,Y)
  J <- 1 + max(0, sum(y*history^2) - sum(Y*z^2))
  h <- colMeans(history)
  spread <- sqrt(mean((h-mean(h))^2))
  da <- rnorm(1L, sd = 1.8/sqrt(J))
  ds <- rnorm(1L, sd = .5*.agls_alpha_sd/sqrt(length(alpha))) -
    runif(1L, .7, 1.7)*spread*da
  mv <- .agls_int_jump(y, field, off, H, beta, ref, discount, pool, alpha,
                       history, slope, ds, da)
  if (is.null(mv) || mv$log_ratio <= -rexp(1L)) NULL else mv
}

# Write a_i = tau[group_i]*exp(chi*g_i) and s_i = a_i*lambda_i.
# Carry z=(B/s,L/(ce*s)) and F(log(s/c))-log(a) unchanged, with
# F(t)=t for t<=0 and expm1(2*t)/2 otherwise. c is a fixed scale
# from the receiver's training volume. For small s this keeps lambda
# fixed. For large s it moves lambda almost inversely to a, protecting
# the largest fitted coefficients. F has a positive derivative everywhere.
.agls_lag_jump <- function(X, layout, y, field, B, L, off, H, tau, lambda, chi,
                           feature, own, rate, ce, beta, ref, discount, dt, dc) {
  tp <- tau * exp(dt)
  cp <- abs(chi+dc)
  a <- tau[1L+own] * exp(chi*feature)
  s <- a * lambda
  r <- dt[1L+own] + (cp-chi)*feature
  ix <- which(r != 0)
  if (!length(ix)) return(NULL)
  h <- .6 / sqrt(pmax(1,colSums(y)[layout$target[ix]]))
  t <- log(s[ix]/h)
  f <- t
  hi <- t>0
  f[hi] <- .5*expm1(2*t[hi])
  fp <- f+r[ix]
  if (any(!is.finite(fp))) return(NULL)
  t1 <- fp
  hi <- fp>0
  t1[hi] <- .5*log1p(2*fp[hi])
  dr <- t1-t
  dl <- dr-r[ix]
  lam <- lambda
  lam[ix] <- lambda[ix] * exp(dl)
  if (any(!is.finite(lam) | lam<=0)) return(NULL)
  # Work in log(tau) and log(lambda). The coefficient-prior normalizers
  # cancel the Jacobian from holding both Gaussian coordinates fixed.
  logratio <- sum(dt + log1p(tau^2) - log1p(tp^2)) - (cp-chi)*rate +
    sum(dl + log1p(lambda[ix]^2) - log1p(lam[ix]^2) +
        2*(pmax(t,0)-pmax(t1,0)))
  B[ix] <- B[ix]*exp(dr)
  L[ix] <- L[ix]*exp(dr)
  Hp <- .agls_product(X,L,layout)
  # Difference the transformed components only.
  db <- numeric(length(B))
  db[ix] <- -B[ix]*expm1(-dr)
  op <- off + .agls_product(X,db,layout)
  change <- op - off + (Hp-H)*beta[-1L]
  logratio <- logratio + sum(y*change-exp(off+H*beta[-1L]+field)*expm1(change))
  if (!is.finite(logratio)) return(NULL)
  rp <- .agls_ref_path(y, Hp, op, discount)
  logratio <- logratio + .agls_log_ref(beta, rp) - .agls_log_ref(beta, ref)
  if (!is.finite(logratio)) return(NULL)
  list(B=B,L=L,off=op,H=Hp,tau=tp,lambda=lam,chi=cp,
       sd=tp[1L+own]*exp(cp*feature)*lam,ref=rp,log_ratio=logratio)
}

.agls_lag_transport <- function(X, layout, y, field, B, L, off, H, tau, lambda, chi,
                                feature, own, rate, ce, beta, ref, discount) {
  choices <- c(if(any(!own))1L, if(any(own))2L, if(any(feature!=0))3L)
  pick <- choices[sample.int(length(choices),1L)]
  dt <- c(0,0)
  dc <- 0
  if (pick==3L) dc <- rnorm(1L,sd=.16) else dt[pick] <- rnorm(1L,sd=.36)
  mv <- .agls_lag_jump(X,layout,y,field,B,L,off,H,tau,lambda,chi,feature,
                       own,rate,ce,beta,ref,discount,dt,dc)
  if (is.null(mv) || mv$log_ratio <= -rexp(1L)) NULL else mv
}
