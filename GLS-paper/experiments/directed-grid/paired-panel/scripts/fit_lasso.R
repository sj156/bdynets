# Fit all directed Poisson autoregressions with a common validation-tuned L1 penalty.
fit_grid_lasso <- function(input) {
  y <- input$Y
  k <- ncol(y)
  calendar <- input$covariates
  lagged <- log1p(rbind(tail(input$pre_history, 1L), head(y, -1L)))
  tr <- input$split$train
  va <- input$split$validation
  te <- input$split$test
  standardize <- getFromNamespace(".gls_study_standardize_from_train", "bdynets")
  x <- standardize(lagged, tr)$X
  z <- cbind(calendar, x)
  p0 <- ncol(calendar)
  weights <- c(rep(0, p0), rep(1, k))
  # glmnet internally normalizes these penalty factors to sum to ncol(z).
  x_train <- x[tr, , drop = FALSE]
  baseline <- cbind(1, calendar[tr, , drop = FALSE])
  lambda_max <- max(vapply(seq_len(k), function(j) {
    fitted <- glm.fit(baseline, y[tr, j], family = poisson())
    stopifnot(fitted$converged)
    max(abs(crossprod(x_train, y[tr, j] - fitted$fitted.values))) / length(tr)
  }, numeric(1))) * k / ncol(z)
  penalty <- c(1.001 * lambda_max * exp(seq(0, log(.001), length.out = 100L)), 0)
  loss <- function(counts, mu) {
    h <- sweep(mu, 1L, counts, "-")
    pos <- counts > 0
    h[pos, ] <- h[pos, , drop = FALSE] + counts[pos] *
      (log(counts[pos]) - log(mu[pos, , drop = FALSE]))
    2 * colMeans(h)
  }
  fits <- lapply(seq_len(k), function(j) {
    fit <- glmnet::glmnet(z[tr, , drop = FALSE], y[tr, j], family = "poisson",
      alpha = 1, lambda = penalty, penalty.factor = weights,
      standardize = FALSE, intercept = TRUE, thresh = 1e-8, maxit = 100000L)
    stopifnot(fit$jerr == 0L, length(fit$lambda) == length(penalty))
    fit
  })
  score_path <- function(rows) {
    rowMeans(vapply(seq_len(k), function(j) {
      mu <- as.matrix(predict(fits[[j]], z[rows, , drop = FALSE], type = "response"))
      loss(y[rows,j], mu)
    }, numeric(length(penalty))))
  }
  by_pair <- matrix(NA_real_, nrow(input$pairs), length(penalty))
  for (j in seq_len(k)) {
    target <- which(input$pairs$target == j)
    by_pair[target, ] <- as.matrix(fits[[j]]$beta[p0 + input$pairs$source[target], , drop = FALSE])
  }
  sizes <- colSums(by_pair != 0)
  validation <- score_path(va)
  best <- order(validation, sizes, -penalty)[1L]
  path <- data.frame(candidate = seq_along(penalty), penalty = penalty, size = sizes,
                     validation_deviance = validation, selected = seq_along(penalty) == best)
  # The test path is scored after the common training/validation choice is locked.
  test_path <- path
  test_path$test_deviance <- score_path(te)
  mu <- vapply(fits, function(fit) {
    as.numeric(predict(fit, z[te, , drop = FALSE], s = penalty[best], type = "response"))
  }, numeric(length(te)))
  colnames(mu) <- colnames(y)
  list(method = "lasso", pairs = input$pairs, coefficients = by_pair[, best],
       selection = by_pair[,best] != 0, mu_test = mu, median_test = qpois(.5,mu),
       validation_path = path, test_path = test_path, lambda = penalty[best],
       test_rows = te, package_version = as.character(utils::packageVersion("glmnet")))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (length(args) != 2L) stop("Rscript fit_lasso.R <input.rds> <fit-directory>")
  out <- file.path(args[2L], "fit.rds")
  checksum <- unname(tools::md5sum(args[1L]))
  if (file.exists(out)) {
    stopifnot(identical(readRDS(out)$input_md5, checksum))
  } else {
    dir.create(args[2L], recursive = TRUE, showWarnings = FALSE)
    result <- fit_grid_lasso(readRDS(args[1L]))
    result$input_md5 <- checksum
    tmp <- tempfile("pending-", tmpdir = args[2L])
    saveRDS(result, tmp)
    if (!file.rename(tmp, out)) stop("Could not save ", out)
  }
}
