# The scale for the joint graph move depends only on the gate field, which is
# held fixed in both directions of this conditional update. Accepted draws
# still use the native v6 energy. No retained acceptance history enters it.
.gmde_hmc_conditional_metric <- function(field, differences, graph) {
  eval <- function(x) .gmde_expw_hmc_target(x,field,differences,graph)
  global_mean_energy <- sum(colSums(field)^2)/nrow(field)
  u <- if (global_mean_energy > 0 && is.finite(global_mean_energy)) {
    (log(2*graph$nu) + log(global_mean_energy/(graph$K*graph$tau^2))/3)/2
  } else graph$u0
  # The graph-constant eigenvector has variance tau^2/(2 nu e^(-2u))^3.
  # h grid points initialize only the metric calculation, never the proposal.
  initial_v <- c(-3,-1.4,0,1.4,2.5)
  best <- vapply(initial_v,function(v) {
    z <- eval(c(u,v)); if (is.null(z)) -Inf else z$logp
  },numeric(1))
  if (all(!is.finite(best))) stop("No finite field-only metric starting point")
  x <- c(u,initial_v[which.max(best)])
  at <- eval(x)
  curvature <- function(pos) {
    H <- vapply(1:2,function(j) {
      d <- numeric(2); d[j] <- 3e-4
      plus <- eval(pos+d); minus <- eval(pos-d)
      if (is.null(plus) || is.null(minus)) return(rep(NA_real_,2))
      (minus$grad-plus$grad)/(2*d[j])
    },numeric(2))
    if (!all(is.finite(H))) return(graph$fisher)
    e <- eigen((H+t(H))/2,symmetric=TRUE)
    # These limits bound preconditioning only; the posterior has full support.
    values <- pmax(.08,pmin(1e7,e$values))
    tcrossprod(sweep(e$vectors,2L,sqrt(values),"*"))
  }
  for (i in 1:6) {
    H <- curvature(x)
    change <- drop(solve(H,at$grad))
    if (max(abs(change)) < 2e-4) break
    change <- change/max(1,abs(change[1])/.45,abs(change[2])/1.2)
    accepted <- FALSE
    for (scale in c(1,.5,.25,.125)) {
      next_x <- x + scale*change
      trial <- eval(next_x)
      if (!is.null(trial) && trial$logp >= at$logp) {
        x <- next_x; at <- trial; accepted <- TRUE; break
      }
    }
    if (!accepted) break
  }
  H <- curvature(x)
  list(center=x,transform=backsolve(chol(H),diag(2)),evaluate=eval)
}

.gmde_hmc_scale_probes <- function() {
  # Fixed Gaussian cubature locations via radical inverses. Both signs and
  # both path lengths are represented. No random stream or graph position.
  radical <- function(index, base) {
    ans <- 0; place <- 1/base
    while (index > 0L) {
      ans <- ans + (index %% base)*place
      index <- index %/% base; place <- place/base
    }
    ans
  }
  z <- vapply(c(2,3,5,7),function(b)
    qnorm(vapply(13:24,radical,numeric(1),base=b)),numeric(12))
  z <- rbind(z,-z)
  list(z=z[,1:2,drop=FALSE],p=z[,3:4,drop=FALSE],steps=rep(c(1L,2L),12))
}

.gmde_hmc_normal_accept <- function(epsilon, steps) {
  # For a standard two-dimensional Gaussian the two squared singular values
  # of each one-coordinate map are s^2 and 1/s^2; E[alpha]=2/(1+s^2).
  a <- 1-epsilon^2/2
  map <- matrix(c(a,-epsilon*(1-epsilon^2/4),epsilon,a),2L)
  if (steps==2L) map <- map %*% map
  b <- sum(map^2)
  2/(1+(b+sqrt(max(0,b^2-4)))/2)
}

.gmde_hmc_probe_accept <- function(mode, graph, probes, epsilon, normal=FALSE) {
  if (normal) {
    mode <- list(center=c(0,0),transform=diag(2),evaluate=function(x) list(logp=-sum(x^2)/2,grad=-x))
  }
  graph$transform <- mode$transform
  n <- nrow(probes$z)
  prob <- numeric(n); logw <- rep(-Inf,n)
  for (j in seq_len(n)) {
    z <- probes$z[j,]; p <- probes$p[j,]
    x <- mode$center + drop(mode$transform%*%z)
    start <- mode$evaluate(x)
    if (is.null(start)) next
    logw[j] <- start$logp + sum(z^2)/2
    end <- .gmde_expw_hmc_integrate(x,p,epsilon,probes$steps[j],graph,mode$evaluate)
    if (!is.null(end))
      prob[j] <- exp(min(0,end$logp-start$logp+(sum(p^2)-sum(end$momentum^2))/2))
  }
  if (all(!is.finite(logw))) return(NA_real_)
  w <- exp(logw-max(logw)); sum(w*prob)/sum(w)
}

.gmde_expw_conditional_hmc_sweep <- function(input,cfg,settings) {
  # The original factory supplies the exact same pre-graph v6 sweep and counters.
  kernel <- .gmde_expw_hmc_sweep(input,cfg,settings)
  environment(kernel)$joint_graph <- .gmde_expw_conditional_graph_kernel(input,cfg,settings)
  kernel
}

.gmde_hmc_warmup_multiplier <- function(warmup,target,bounds=NULL) {
  if (is.null(bounds)) bounds <- c(.4,2.5)
  stopifnot(is.numeric(bounds),length(bounds)==2L,all(is.finite(bounds)),
            bounds[1L]>0,bounds[1L]<=1,bounds[2L]>=1)
  log_bounds <- log(bounds)
  log_multiplier <- 0
  frozen_log <- 0
  smooth_n <- 0L
  list(value=function(iteration) exp(if(iteration<=warmup) log_multiplier else frozen_log),
       adapt=function(iteration,probability) {
         if (iteration<=warmup) {
           gain <- .38/(1+iteration/16)^.62
           log_multiplier <<- min(log_bounds[2L],max(log_bounds[1L],log_multiplier+gain*(probability-target)))
           if (iteration>floor(.8*warmup)) {
             smooth_n <<- smooth_n+1L
             frozen_log <<- frozen_log+(log_multiplier-frozen_log)/smooth_n
           }
         }
       })
}

.gmde_expw_conditional_graph_kernel <- function(input,cfg,settings,fixed_log_kappa=NULL) {
  if (!is.null(fixed_log_kappa))
    stopifnot(is.numeric(fixed_log_kappa),length(fixed_log_kappa)==1L,is.finite(fixed_log_kappa))
  g <- .gmde_expw_hmc_geometry(input,cfg)
  probes <- .gmde_hmc_scale_probes()
  normal_accept <- function(e) mean(vapply(1:2,function(L) .gmde_hmc_normal_accept(e,L),numeric(1)))
  reference <- uniroot(function(e) normal_accept(e)-settings$target,c(1.42,2.3))$root
  slope <- (normal_accept(reference+.01)-normal_accept(reference-.01))/.02
  norm_probe <- .gmde_hmc_probe_accept(NULL,g,probes,reference,TRUE)
  stopifnot(slope<0,is.finite(norm_probe))
  local({
    warmup_scale <- .gmde_hmc_warmup_multiplier(cfg$warmup,settings$target)
    previous <- 0L
    function(state,iteration) {
      stopifnot(iteration==previous+1L,
                is.null(fixed_log_kappa) || identical(state$u,fixed_log_kappa))
      previous <<- iteration
      field <- state$field[g$ids,,drop=FALSE]
      diff <- field[-nrow(field),,drop=FALSE]-field[-1L,,drop=FALSE]
      mode <- .gmde_hmc_conditional_metric(field,diff,g)
      graph <- g; graph$transform <- mode$transform
      a <- .gmde_hmc_probe_accept(mode,graph,probes,reference)
      # Match the change in expected acceptance versus the Gaussian reference.
      # Clamp only this field-specific proposal scale, not the target.
      calibrated <- reference
      if (is.finite(a))
        calibrated <- min(1.25*reference,max(.75*reference,reference - (a-norm_probe)/slope))
      mult <- warmup_scale$value(iteration)
      epsilon <- calibrated * mult * runif(1,.94,1.06)
      L <- sample.int(2L,1L)
      if (!is.null(fixed_log_kappa)) {
        # Keep the archived field-only step calibration. Restrict the real
        # leapfrog to log h, with its conditional metric at fixed log kappa.
        # For covariance B B', the h-h precision is ||B^{-1} e_h||^2.
        scale_h <- 1/sqrt(sum(backsolve(mode$transform,c(0,1))^2))
        graph$transform <- matrix(c(0,scale_h),ncol=1L)
      }
      momentum <- rnorm(ncol(graph$transform))
      log_uniform <- log(runif(1))
      move <- .gmde_expw_hmc_move(state,input,graph,epsilon,L,momentum,log_uniform)
      stopifnot(is.null(fixed_log_kappa) || identical(move$state$u,fixed_log_kappa))
      move$diagnostic <- c(epsilon=epsilon,steps=L,accept_prob=move$probability,
           delta_H=move$energy_error,divergent=as.integer(move$divergent),multiplier=mult,
           field_scale=calibrated,scale_u=sqrt(sum(graph$transform[1,]^2)),
           scale_v=sqrt(sum(graph$transform[2,]^2)))
      warmup_scale$adapt(iteration,move$probability)
      move
    }
  })
}
