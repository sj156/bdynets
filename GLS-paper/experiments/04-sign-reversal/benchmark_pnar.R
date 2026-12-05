# Rscript --vanilla benchmark_pnar.R REP_DIR [rho-NNN]
# Target-specific log-linear PNAR benchmarks used in the directed-grid paper study.
source_file_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(gsub("~+~", " ", source_file_arg, fixed=TRUE))), "study_io.R"))
source(file.path(dirname(normalizePath(gsub("~+~", " ", source_file_arg, fixed=TRUE))), "driver-options.R"))
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:3)
orders <- if(length(args)==3L) as.integer(args[3L]) else 1:2
stopifnot(all(orders %in% 1:2),!anyNA(orders))
root <- normalizePath(args[1L], mustWork = TRUE)
manifest <- read.csv(file.path(root, "panels.csv"), stringsAsFactors = FALSE)
study <- function(name) getFromNamespace(paste0(".gls_study_", name), "bdynets")
control <- bdynets::gls_study_control("full")

write_means <- function(x, dest) {
  bdynets::bdynets_atomic_write(dest, function(tmp)
    write.table(unname(x), tmp, sep = ",", quote = FALSE, row.names = FALSE, col.names = FALSE))
}

run_panel <- function(case) {
  folder <- s4_case(root,case)
  input <- file.path(folder,s4_data_name())
  sha <- study_sha256(input)
  stopifnot(identical(sha, manifest$panel_sha256[manifest$case == case]))
  panel <- readRDS(input)
  y <- panel$Y
  W <- panel$graph$W
  train <- panel$split$train
  validation <- panel$split$validation
  test <- panel$split$test
  stopifnot(identical(dim(y), c(450L, 30L)), identical(train, 1:300),
            identical(validation, 301:375), identical(test, 376:450),
            identical(dim(panel$covariates), c(450L, 0L)), nrow(panel$pre_history) == 1L,
            identical(colnames(y), colnames(panel$pre_history)),
            identical(dim(W), c(30L, 30L)), max(abs(W - (1 - diag(30)) / 29)) < 1e-12)
  lagged <- log1p(rbind(tail(panel$pre_history, 1L), head(y, -1L)))
  standardized <- study("standardize_from_train")(lagged, train)
  for (p in orders) {
    # The reference PNAR(2) design repeats the first available lag in row 1.
    fit <- study("fit_pnar")(y, standardized$X, panel$covariates, train, W, p)
    predictions <- study("predict_pnar")(fit, c(validation, test), control)$mean
    stopifnot(identical(dim(predictions), c(150L, 30L)), all(is.finite(predictions)),
              all(predictions > 0))
    checks <- do.call(rbind, lapply(seq_len(ncol(y)), function(a) {
      part <- fit$fits[[a]]
      z <- part$design[train, , drop = FALSE]
      mu <- exp(as.vector(z %*% part$coef))
      data.frame(target = colnames(y)[a], rank = qr(z)$rank, parameters = ncol(z),
                 max_abs_mean_score = max(abs(crossprod(z, y[train, a] - mu))) / length(train))
    }))
    stopifnot(all(checks$rank == checks$parameters), max(checks$max_abs_mean_score) < 1e-6)
    test_mu <- tail(predictions, length(test))
    obs <- y[test, , drop = FALSE]
    dev <- test_mu - obs
    positive <- obs > 0
    dev[positive] <- dev[positive] + obs[positive] * log(obs[positive] / test_mu[positive])
    method <- paste0("pnar-", p)
    dest <- file.path(s4_methods(folder), method)
    dir.create(dest, recursive = TRUE, showWarnings = FALSE)
    metrics <- data.frame(method, mae = mean(abs(obs - test_mu)), deviance = 2 * mean(dev),
                          test_cells = length(test_mu), panel_sha256 = sha)
    saved <- list(coefficients = lapply(fit$fits, "[[", "coef"), order = p,
                  center = standardized$center, scale = standardized$scale,
                  W = W, split = panel$split, panel_sha256 = sha,
                  package_version = as.character(packageVersion("bdynets")))
    write_means(head(predictions, length(validation)), file.path(dest, "validation-mean.csv"))
    write_means(test_mu, file.path(dest, "test-mean.csv"))
    bdynets::bdynets_atomic_write(file.path(dest, "fit.rds"), function(tmp) saveRDS(saved, tmp))
    bdynets::bdynets_atomic_write(file.path(dest, "fit-checks.csv"),
                                  function(tmp) write.csv(checks, tmp, row.names = FALSE))
    bdynets::bdynets_atomic_write(file.path(dest, "metrics.csv"),
                                  function(tmp) write.csv(metrics, tmp, row.names = FALSE))
    message(case, " ", method, ": MAE ", signif(metrics$mae, 7),
            ", deviance ", signif(metrics$deviance, 7))
  }
}
cases <- c("rho-015", "rho-020", "rho-025", "rho-030")
if (length(args) >= 2L) cases <- match.arg(args[2], cases)
for (case in cases) run_panel(case)
