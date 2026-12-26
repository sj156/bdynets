library(bdynets)
set.seed(1701)
graph <- gls_grid(2)
n <- 80L
k <- nrow(graph$edges)
Q <- cbind(daily = sin(seq_len(n) * pi/12))
Y <- matrix(0, n, k)
for (t in seq_len(n)) {
  lag <- if (t == 1L) rep(2, k) else Y[t-1L, ]
  Y[t, ] <- rpois(k, exp(.55 + .25 * Q[t, 1] + .25 * log1p(graph$W %*% lag)))
}
cfg <- gls_control("smoke", nb_size_prior = c(median = 200, log_sd = 1.5), n_chains = 1L, n_iter = 20L, burn_mcmc = 8L,
  predictive_draws = 12L, parallel_chains = FALSE)
result <- gls_rolling_comparison(Y, graph, Q, control = cfg, neural_profile = "smoke",
  sa_options = list(grid = expand.grid(discount = c(.8,.95), phi = .5, sigma = .1),
                    tuning_particles = 40L, particles = 100L))
stopifnot(identical(result$split$test, 41:80), nrow(result$metrics) == 8L)
for (f in result$forecasts) {
  obs <- Y[41:80,,drop=FALSE]
  stopifnot(identical(dim(f$mean),dim(obs)), all(is.finite(f$mean)))
}
print(result$metrics, digits = 4, row.names = FALSE)
