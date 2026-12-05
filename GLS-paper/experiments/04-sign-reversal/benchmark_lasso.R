#!/usr/bin/env Rscript
# Usage: Rscript benchmark_lasso.R results/pilot/rep-001/rho-015 [...]
# Forecast matrices have test/validation times in rows and series in columns.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(dirname(normalizePath(gsub("~+~", " ", script, fixed=TRUE))), "driver-options.R"))
suppressPackageStartupMessages(library(glmnet))

deviance <- function(y, mu) {
  if (is.null(dim(y)) && is.matrix(mu)) y <- matrix(y, nrow(mu), ncol(mu))
  ans <- mu - y
  positive <- y > 0
  ans[positive] <- ans[positive] + y[positive] * log(y[positive] / mu[positive])
  2 * ans
}

write_matrix <- function(x, path) {
  write.table(unname(x), path, row.names = FALSE, col.names = FALSE, sep = ",")
}

fit_panel <- function(path) {
  panel_path <- file.path(path,s4_data_name())
  p <- readRDS(panel_path)
  y <- unname(p$Y)
  stopifnot(identical(dim(y), c(450L, 30L)), all(p$split$train == seq_len(300L)),
            identical(as.integer(p$split$validation), 301:375),
            identical(as.integer(p$split$test), 376:450))
  A <- unname(p$graph$A)
  stopifnot(identical(dim(A), c(30L, 30L)), all(A == 1 - diag(30L)))
  nn_input <- file.path(s4_methods(path), "graph-wavenet", "input")
  dir.create(nn_input, recursive = TRUE, showWarnings = FALSE)
  write_matrix(y, file.path(nn_input, "Y.csv"))
  write_matrix(A, file.path(nn_input, "A.csv"))
  out <- file.path(s4_methods(path), "poisson-lasso")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)

  train <- p$split$train
  valid <- p$split$validation
  test <- p$split$test
  x <- pmin(rbind(as.numeric(p$pre_history), head(y, -1)), 6)
  xt <- x[train, , drop = FALSE]
  yt <- y[train, , drop = FALSE]
  # A single fraction (relative to each target's training-only null-model
  # lambda max) is chosen by joint validation deviance.
  fractions <- exp(seq(0, log(0.001), length.out = 60L))
  lambda_max <- apply(abs(crossprod(xt, scale(yt, center = TRUE, scale = FALSE))) /
                        nrow(xt), 2, max)
  fits <- vector("list", ncol(y))
  loss <- matrix(NA_real_, length(fractions), ncol(y))
  for (a in seq_len(ncol(y))) {
    fits[[a]] <- glmnet(xt, yt[, a], family = "poisson", alpha = 1, standardize = FALSE,
                         intercept = TRUE, lambda = 1.00001 * max(lambda_max[a], 1e-10) * fractions,
                         control = list(thresh = 1e-9, maxit = 1000000))
    stopifnot(length(fits[[a]]$lambda) == length(fractions))
    mu <- predict(fits[[a]], x[valid,,drop = FALSE], type = "response")
    loss[,a] <- colMeans(deviance(y[valid,a], mu))
  }
  best <- which.min(rowMeans(loss))
  beta <- t(vapply(fits, function(f) as.numeric(f$beta[,best]), numeric(ncol(y))))
  b0 <- vapply(fits, function(f) as.numeric(f$a0[best]), numeric(1))
  pred <- function(rows) exp(sweep(x[rows,,drop = FALSE] %*% t(beta), 2, b0, "+"))
  test_mu <- pred(test)
  stopifnot(all(is.finite(test_mu)), all(test_mu > 0),
            abs(mean(deviance(y[valid,], pred(valid))) - mean(loss[best,])) < 1e-8)
  write_matrix(beta, file.path(out, "coefficients.csv"))
  write_matrix(pred(valid), file.path(out, "validation-mean.csv"))
  write_matrix(test_mu, file.path(out, "test-mean.csv"))
  write.csv(data.frame(fraction = fractions, validation_deviance = rowMeans(loss),
                       selected = seq_along(fractions) == best),
            file.path(out, "tuning.csv"), row.names = FALSE)
  saveRDS(list(intercept = b0, coefficients = beta, lambda = vapply(fits, function(f) f$lambda[best], numeric(1)),
               fraction = fractions[best], panel_md5 = unname(tools::md5sum(panel_path)),
               package_version = as.character(packageVersion("glmnet"))), file.path(out, "fit.rds"))
  write.csv(data.frame(method = "poisson-lasso", mae = mean(abs(y[test, ] - test_mu)),
                       deviance = mean(deviance(y[test, ], test_mu)), test_cells = length(test_mu)),
            file.path(out, "metrics.csv"), row.names = FALSE)

  # Scoring happens after forecasts and their validation rule have been written.
  truth <- readRDS(file.path(path, "truth.rds"))
  before <- unname(truth$A_pre)
  after <- unname(truth$A_post)
  stopifnot(all(before == -after))
  categories <- list(cross = row(beta) != col(beta), self = row(beta) == col(beta))
  structure <- do.call(rbind, lapply(names(categories), function(nm) {
    keep <- categories[[nm]]
    active <- before[keep] != 0 | after[keep] != 0
    selected <- beta[keep] != 0
    tp <- sum(selected & active)
    data.frame(group = nm, TP = tp, FP = sum(selected & !active), FN = sum(!selected & active),
               precision = if (any(selected)) tp / sum(selected) else NA_real_,
               recall = tp / sum(active),
               joint_sign_recovery = mean((selected & sign(beta[keep]) == sign(before[keep]) &
                                             sign(beta[keep]) == sign(after[keep]))[active]),
               pre_sign_recovery = mean(sign(beta[keep][active]) == sign(before[keep][active])),
               post_sign_recovery = mean(sign(beta[keep][active]) == sign(after[keep][active])),
               raw_effect_rmse = sqrt(mean(c((beta[keep] - before[keep])^2,
                                             (beta[keep] - after[keep])^2))))
  }))
  write.csv(structure, file.path(out, "structural.csv"), row.names = FALSE)
  message("Completed ", path)
}
args <- commandArgs(TRUE)
if (!length(args)) stop("Supply at least one rho-panel directory")
for (path in args) fit_panel(normalizePath(path, mustWork = TRUE))
