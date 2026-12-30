# Run from workstations with Rscript --vanilla count/check.R.
source("count/engine.R")
source("count/tests.R")

# Small deterministic two-series panel. The graph is asymmetric. One series
# is isolated. Include fractional prehistory, one constant lag, a validation
# quality exclusion and an unscored gap before a single test origin.
n <- 36L
i <- seq_len(n)
Y <- cbind(a = 1 + (7 * i + i^2) %% 11, b = 2 + (2 * i + i^2) %% 13)
W <- matrix(c(0, 1, 0, 0), nrow = 2L, byrow = TRUE)
history <- cbind(sin(i / 3), cos(i / 4))
d <- list(app = "chicago", Y = Y, tr = 1:32, te = 36L,
          graph = list(W = W), Q = cbind(trend = i / n, season = sin(i / 5)),
          history = history - mean(history[1:32, ]),
          lag_counts = list("1" = rbind(c(1.5, 2), Y[-n, ]),
                            "2" = cbind(a = rep(4, n), b = c(2, 3, Y[1:34, 2]))),
          pairs = data.frame(target = rep(c(1, 1, 2), 2), source = rep(c(1, 2, 2), 2),
                             lag = rep(1:2, each = 3)),
          quality = matrix(TRUE, n, 2))
d$quality[29, 1] <- FALSE
fits <- check_count_panel(d, "smoke")
stopifnot(fits$pnar$metadata$validation_n == 15L)

# Reconstruct the inner PNAR(1) pooled prediction outside the engine.
training <- 1:24
validation <- 25:32
lag <- log1p(d$lag_counts[["1"]])
z <- sweep(sweep(lag, 2L, colMeans(lag[training, ])), 2L, apply(lag[training, ], 2L, sd), "/")
h <- history - mean(history[training, ])
X <- rbind(cbind(1, d$Q, h[, 1], z[, 1], z[, 2]),
           cbind(1, d$Q, h[, 2], z[, 2], 0))
b <- glm.fit(X[c(training, n + training), ], c(Y[training, ]), family = poisson())$coefficients
mu <- matrix(exp(X[c(validation, n + validation), ] %*% b), ncol = 2L)
mae <- mean(abs(mu - Y[validation, ])[d$quality[validation, ]])
tuning <- fits$pnar$metadata$tuning
stopifnot(abs(tuning$mae[tuning$method == "pnar1-pool"] - mae) < 1e-10,
          all(.count_inputs(d, training, 1:2)$terms[[1]][, 3] == 0))

# Changing unavailable outcomes cannot affect predictions with fixed lag inputs.
hidden <- d
hidden$Y[-d$tr, ] <- NA_real_
for (m in c("pnar", "ridge", "lasso")) {
  check <- run_count(hidden, m, "smoke", 333L, 1L)
  stopifnot(identical(fits[[m]], check))
}
bad <- d
bad$quality[validation, ] <- FALSE
stopifnot(inherits(try(run_count(bad, "pnar", "pilot", 1L, 1L), silent = TRUE), "try-error"),
          inherits(try(run_count(d, "pnar3-site", "pilot", 1L, 1L), silent = TRUE), "try-error"))
bad <- d
bad$Q[d$te, 2L] <- 0
# Deterministically force opposite log-rate extremes to exercise the error path.
bad$Q[, 1L] <- log(d$Y[, 1])
bad$Q[d$te, 1L] <- 1e10
stopifnot(inherits(try(run_count(bad, "pnar1-site", "pilot", 1L, 1L), silent = TRUE), "try-error"))
cat("Passed count benchmark checks.\n")
