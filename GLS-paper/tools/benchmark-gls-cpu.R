# Run from the repository root with Rscript GLS-paper/tools/benchmark-gls-cpu.R
# Use fresh R processes so BLAS limits apply before the libraries load.
args <- commandArgs(TRUE)
run_case <- function(lib, result) {
  .libPaths(c(lib, .libPaths()))
  library(bdynets, lib.loc = lib)
  stopifnot(identical(find.package("bdynets"), normalizePath(file.path(lib, "bdynets"))))
  set.seed(87)
  z <- matrix(rnorm(240 * 99), 240)
  parts <- bdynets:::.gls_solve(z, runif(240), runif(99, .1, 1), rnorm(99))
  cfg <- gls_control(n_iter = 60L, burn_mcmc = 30L, n_chains = 1L,
    parallel_chains = FALSE, startup_min_static_acceptance = 0,
    startup_min_static_accepts = 0L, discount_update = "collapsed")
  one_fit <- function(side, lags) {
    set.seed(418 + side)
    graph <- gls_grid(side)
    k <- nrow(graph$edges)
    Y <- matrix(1 + rpois(240*k, 8), 240)
    Q <- cbind(sin(1:240), cos(1:240))
    elapsed <- system.time(fit <- gls_fit_general(Y, graph, Q, control = cfg,
      pre_history = matrix(8, 12, k), lags = lags))[["elapsed"]]
    stopifnot(all(is.finite(fit$B)), length(fit$B) > 0L)
    list(seconds = elapsed, B = fit$B)
  }
  saveRDS(list(solve = parts, fits = list(
    "8 x 1" = one_fit(2L, 1L), "24 x 1" = one_fit(3L, 1L),
    "48 x 1" = one_fit(4L, 1L), "24 x 3" = one_fit(3L, c(1L, 3L, 12L)))),
    result, compress = FALSE)
}

if (length(args) == 3L && args[1] == "--worker") {
  run_case(args[2], args[3])
  quit(save = "no")
}
if (length(args) || !file.exists("bdynets/src/gls-kernels.cpp"))
  stop("Run Rscript GLS-paper/tools/benchmark-gls-cpu.R from the repository root.")
Sys.setenv(OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1, OMP_NUM_THREADS = 1,
           VECLIB_MAXIMUM_THREADS = 1, BLIS_NUM_THREADS = 1)
print(sessionInfo())
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
run <- function(bin, arguments) {
  log <- tempfile()
  status <- system2(file.path(R.home("bin"), bin), shQuote(arguments),
                    stdout = log, stderr = log)
  if (status != 0L) stop(paste(readLines(log, warn = FALSE), collapse = "\n"))
}
# Build in disposable copies. Neither the checkout nor installed packages change.
scratch <- tempfile("gls-cpu-")
dir.create(scratch)
variants <- c("serial", "syrk")
libs <- setNames(file.path(scratch, variants), variants)
for (v in variants) {
  message("Building ", v)
  dir.create(libs[v])
  stopifnot(file.copy("bdynets", libs[v], recursive = TRUE))
  src <- file.path(libs[v], "bdynets")
  target <- file.path(libs[v], "library")
  dir.create(target)
  if (v == "syrk") cat("\nPKG_CPPFLAGS += -DBDYNETS_BENCHMARK_DSYRK\n",
                       file = file.path(src, "src", "Makevars"), append = TRUE)
  run("R", c("CMD", "INSTALL", "--preclean", "-l", target, src))
  libs[v] <- target
}
results <- list()
for (i in 1:3) {
  for (v in if (i == 2L) rev(variants) else variants) {
    message("Run ", i, " of 3, ", v)
    out <- tempfile()
    run("Rscript", c(script, "--worker", libs[v], out))
    result <- readRDS(out)
    results[[v]][[i]] <- result
  }
  stopifnot(isTRUE(all.equal(results$serial[[i]]$solve, results$syrk[[i]]$solve,
                             tolerance = 1e-10)))
}
timing <- function(runs) {
  times <- sapply(runs, function(x) vapply(x$fits, function(y) y$seconds, numeric(1)))
  apply(times, 1, median)
}
a <- timing(results$serial)
b <- timing(results$syrk)
delta <- vapply(names(a), function(n) max(abs(results$serial[[1]]$fits[[n]]$B -
                                               results$syrk[[1]]$fits[[n]]$B)), numeric(1))
print(data.frame(series_x_lags = names(a), serial_s = a, syrk_s = b,
                 speedup = round(a/b, 2), max_abs_B_diff = delta), row.names = FALSE)
