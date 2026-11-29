# Particle helpers and one-edge rolling forecasts on the original study RNG stream.
clamp <- function(x, lower, upper) pmin(pmax(x, lower), upper)

log_mean_exp <- function(x) {
  centre <- max(x)
  centre + log(mean(exp(x - centre)))
}

systematic_resample <- function(weight) {
  n <- length(weight)
  u <- (runif(1L) + 0:(n - 1L)) / n
  # Keep rounded cumulative probabilities monotone when the last weights underflow.
  cs <- pmin(1, cumsum(weight))
  cs[n] <- 1
  pmin(findInterval(u, cs) + 1L, n)
}

filter_one_edge <- function(y, truth, spec, particles, edge_seed, cfg) {
  set.seed(edge_seed)
  TT <- length(y)
  test_rows <- (cfg$validation_end + 1L):cfg$total
  H <- length(test_rows)
  prior_mean <- max(mean(y[seq_len(cfg$prior_window)]), 0.1)
  mu <- qlogis(spec$discount_centre)
  stationary_sd <- spec$innovation_sd / sqrt(1 - spec$ar_coefficient^2)
  aa <- rep(cfg$prior_shape, particles)
  bb <- aa / prior_mean
  z <- rnorm(particles, mu, stationary_sd)

  prediction <- predictive_median <- lower <- upper <- log_score <- ess_fraction <- numeric(H)
  discount_mean <- numeric(H)
  test_index <- 0L

  for (tt in seq_len(TT)) {
    z <- rnorm(
      particles,
      mu + spec$ar_coefficient * (z - mu),
      spec$innovation_sd)
    discount <- clamp(plogis(z), 1e-5, 1 - 1e-5)
    prior_shape <- discount * aa
    prior_rate <- discount * bb
    loglik <- dnbinom(
      y[tt], size = prior_shape,
      prob = prior_rate / (prior_rate + 1), log = TRUE)

    if (tt > cfg$validation_end) {
      test_index <- test_index + 1L
      prediction[test_index] <- mean(prior_shape / prior_rate)
      log_score[test_index] <- log_mean_exp(loglik)
      predictive_draw <- rnbinom(
        particles, size = prior_shape,
        prob = prior_rate / (prior_rate + 1))
      limits <- unname(quantile(
        predictive_draw, c(0.025, 0.5, 0.975), type = 1, names = FALSE))
      lower[test_index] <- limits[1L]
      predictive_median[test_index] <- limits[2L]
      upper[test_index] <- limits[3L]
      discount_mean[test_index] <- mean(discount)
    }

    centre <- max(loglik)
    weight <- exp(loglik - centre)
    weight <- weight / sum(weight)
    if (tt > cfg$validation_end) {
      ess_fraction[test_index] <- 1 / sum(weight^2) / particles
    }
    aa <- prior_shape + y[tt]
    bb <- prior_rate + 1
    index <- systematic_resample(weight)
    aa <- aa[index]
    bb <- bb[index]
    z <- z[index]
  }

  data.frame(
    Time = test_rows,
    Observed = y[test_rows],
    TrueIntensity = truth[test_rows],
    Prediction = prediction,
    PredictiveMedian = predictive_median,
    Lower95 = lower,
    Upper95 = upper,
    LogPredictive = log_score,
    PosteriorMeanDiscount = discount_mean,
    ParticleESSFraction = ess_fraction)
}
