# Pair the two strengths at each time bin. A bin with a larger rate can
# consume more waiting times, so a shared initial seed alone is insufficient.
study1_clock_count <- function(rate, next_wait) {
  clock <- numeric(length(rate))
  count <- integer(length(rate))
  while (any(clock <= 1)) {
    clock <- clock + next_wait() / rate
    count <- count + (clock <= 1)
  }
  count
}

study1_paired_signal_panel <- function(profile, seed, neighbor_slope) {
  waiting <- list()
  exp_wait <- function(chol_R) {
    z <- drop(stats::rnorm(nrow(chol_R)) %*% chol_R)
    -stats::pnorm(z, log.p = TRUE)
  }
  # Record the arrivals actually used by the original generator at each time.
  # Its graph, copula dependence, row ordering and random stream are preserved.
  copula_poisson <- function(rate, chol_R) {
    bin <- list()
    counts <- study1_clock_count(rate, function() {
      next_wait <- exp_wait(chol_R)
      bin[[length(bin) + 1L]] <<- next_wait
      next_wait
    })
    waiting[[length(waiting) + 1L]] <<- bin
    counts
  }
  baseline_generator <- study1_lag1_panel
  environment(baseline_generator) <- environment()
  panel <- baseline_generator("T100-error25", profile, seed)

  k <- ncol(panel$Y)
  B <- 0.2 * diag(k) + neighbor_slope * (panel$true_A / pmax(1, rowSums(panel$true_A)))
  chol_R <- chol(0.5 ^ abs(outer(seq_len(k), seq_len(k), "-")))
  Y <- mu <- matrix(0, length(waiting), k)
  previous <- rep(1, k)
  # Extra arrivals in the strong trajectory come from a dedicated stream.
  # They cannot consume an innovation assigned to a later baseline time bin.
  set.seed((as.double(seed) + 1e9) %% .Machine$integer.max)
  for (t in seq_along(waiting)) {
    mu[t, ] <- exp(0.2 + B %*% log1p(previous))
    bin <- waiting[[t]]
    event <- 0L
    previous <- Y[t, ] <- study1_clock_count(mu[t, ], function() {
      event <<- event + 1L
      if (event <= length(bin)) bin[[event]] else exp_wait(chol_R)
    })
  }
  keep <- tail(seq_along(waiting), nrow(panel$Y))
  panel$Y <- Y[keep, , drop = FALSE]
  panel$lambda <- mu[keep, , drop = FALSE]
  panel$pre_history <- Y[keep[1L] - c(2L, 1L), , drop = FALSE]
  panel$base <- B
  panel$neighbor_slope <- neighbor_slope
  panel
}

experiment_catalog[["01-graph-error"]]$optional_sources <-
  list(`T100-error25-strong` = "01-graph-error/strong-signal.R")
experiment_catalog[["01-graph-error"]]$generator <- function(scenario, profile, seed) {
  if (identical(scenario, "T100-error25-strong")) {
    panel <- study1_paired_signal_panel(profile, seed, neighbor_slope = 0.60)
    panel$scenario <- scenario
    return(panel)
  }
  study1_lag1_panel(scenario, profile, seed)
}
