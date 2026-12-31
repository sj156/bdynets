# Log density with respect to sigma (rather than log sigma), omitting
# constants independent of sigma. D = M expm1(sigma^2).
.agls_sigma_density <- function(sigma,volume,prior) {
  if(is.null(prior)) return(-.5*(sigma*qnorm(.975)/log(2))^2)
  t <- sigma^2
  logD <- log(volume)+t+log(-expm1(-t))
  jac <- log(sigma)+t-.5*logD
  if (prior=="light") jac-.5*exp(logD)*qnorm(.975)^2 else
    jac-3.5*(max(logD,0)+log1p(exp(-abs(logD))))
}

.agls_dispersion_jump <- function(y,field,off,H,beta,ref,discount,pool,alpha,
                                   history,slope,sigma,volume,prior,step=NULL,log_effect=field) {
  # Increments are jointly symmetric. SD changes are additive in the
  # positive parameters. Keep omega and all standardized innovations fixed.
  if (is.null(step)) {
    Y <- colSums(y)
    z <- colSums(history*y)/pmax(1,Y)
    spread <- sd(colMeans(history))
    J <- 1+max(0,sum(y*history^2)-sum(Y*z^2))
    da <- rnorm(1,sd=2.5/sqrt(J))
    ds <- rnorm(1,sd=.35*.agls_alpha_sd/sqrt(length(alpha))) -
              runif(1,.8,1.6)*spread*da
    dv <- -runif(1,.02,.28)*ds
    dm <- runif(1,0,1)*dv
  } else {
    da <- step[1]; ds <- step[2]; dv <- step[3]; dm <- step[4]
  }
  sp <- sigma+dv
  if (!is.finite(sp) || sp<=0 || exp(pool$log_global)+ds<=0) return(NULL)
  # The NB log exposure is held fixed in this move.
  change <- dv*((log_effect+.5*sigma^2)/sigma-sigma-.5*dv)
  move <- .agls_int_jump(y,field,off,H,beta,ref,discount,pool,alpha,history,
                          slope,ds,da,change,dm)
  if(is.null(move)) return(NULL)
  move$log_ratio <- move$log_ratio+.agls_sigma_density(sp,volume,prior)-
                                  .agls_sigma_density(sigma,volume,prior)
  if(!is.finite(move$log_ratio))return(NULL)
  move$sigma <- sp
  move
}
