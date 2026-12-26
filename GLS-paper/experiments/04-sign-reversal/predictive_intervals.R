# Pointwise count quantiles for replaying the Study 4 fitted models.
count_mixture_intervals <- function(lambda, probabilities, sizes) {
  if (is.null(sizes)) return(poisson_mixture_intervals(lambda, probabilities))
  shape <- dim(lambda)
  stopifnot(length(sizes)==shape[3], all(is.finite(sizes) & sizes>0))
  lim <- bdynets:::.gls_nb_intervals(matrix(lambda,ncol=shape[3]), sizes, probabilities)
  list(lower=matrix(lim[,1],shape[1]),upper=matrix(lim[,2],shape[1]))
}

poisson_mixture_intervals <- function(lambda, probabilities=c(.05,.95)) {
  shape <- dim(lambda)
  stopifnot(length(shape)==3L,length(probabilities)==2L,
            all(is.finite(lambda)),all(lambda>=0),
            all(probabilities>0 & probabilities<1),probabilities[1]<probabilities[2])
  rates <- matrix(lambda,nrow=shape[1]*shape[2])
  max_rate <- apply(rates,1,max)
  quantile <- function(prob) {
    lower <- rep(-1,nrow(rates))
    upper <- qpois(prob,max_rate)
    repeat {
      active <- which(upper-lower>1)
      if(!length(active)) break
      middle <- floor((lower[active]+upper[active])/2)
      cdf <- rowMeans(matrix(ppois(middle,rates[active,,drop=FALSE]),nrow=length(active)))
      left <- cdf>=prob
      upper[active[left]] <- middle[left]
      lower[active[!left]] <- middle[!left]
    }
    cdf <- rowMeans(matrix(ppois(upper,rates),nrow=nrow(rates)))
    previous <- rowMeans(matrix(ppois(upper-1,rates),nrow=nrow(rates)))
    stopifnot(all(cdf>=prob-1e-12),all(previous<prob+1e-12))
    matrix(upper,nrow=shape[1],ncol=shape[2])
  }
  list(lower=quantile(probabilities[1]),upper=quantile(probabilities[2]))
}

# Replay the original sa-PGSS predictive particles. Computing four quantiles
# preserves its random-number consumption and also verifies the archived 95% bounds.
replay_sa_pgss_intervals <- function(y,parameters,n,rows) {
  m <- qlogis(parameters$discount)
  phi <- parameters$phi
  sigma <- parameters$sigma
  z <- rnorm(n,m,sigma/sqrt(1-phi^2))
  alpha <- rate <- rep(1,n)
  out <- matrix(NA_real_,length(rows),5L,
                dimnames=list(NULL,c("mean","lower95","lower90","upper90","upper95")))
  for(t in seq_len(max(rows))) {
    z <- rnorm(n,m+phi*(z-m),sigma)
    d <- plogis(z)
    size <- d*alpha
    rate_prior <- d*rate
    mu <- alpha/rate
    log_weight <- dnbinom(y[t],size=size,mu=mu,log=TRUE)
    pivot <- max(log_weight)
    weight <- exp(log_weight-pivot)
    if(t>=rows[1L]) {
      count <- rnbinom(n,size=size,mu=mu)
      bounds <- quantile(count,c(.025,.05,.95,.975),names=FALSE,type=1)
      out[t-rows[1L]+1L,] <- c(mean(mu),bounds)
    }
    cumulative <- pmin(1,cumsum(weight/sum(weight)))
    cumulative[n] <- 1
    draws <- ((seq_len(n)-1L)+runif(1L))/n
    ancestors <- pmin(n,findInterval(draws,cumulative)+1L)
    alpha <- size[ancestors]+y[t]
    rate <- rate_prior[ancestors]+1
    z <- z[ancestors]
  }
  out
}

