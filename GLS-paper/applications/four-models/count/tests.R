# Source count/engine.R, then this script. The functions do not write files.
# check_count_panel(d) fits every admitted order and checks the selected refit.
check_count_panel <- function(d, profile = "pilot", seed = 132L) {
  tag <- paste0("pnar", seq_along(d$lag_counts))
  methods <- c("pnar", paste0(tag, "-pool"), paste0(tag, "-site"),
               "baseline-pool", "own-pool", "ridge", "lasso")
  result <- lapply(methods, function(method) {
    tryCatch(run_count(d, method, profile, seed, 1L),
             error = function(e) list(error = conditionMessage(e)))
  })
  names(result) <- methods
  valid <- d$quality[d$te, , drop = FALSE]
  if (!is.null(d$mask)) stopifnot(all(valid == d$mask))
  for (m in methods) {
    fit <- result[[m]]
    if (length(fit$error)) {
      if (!endsWith(m, "-site")) stop(m, " failed. ", fit$error)
      next
    }
    stopifnot(identical(dim(fit$mu), dim(valid)), all(is.finite(fit$mu)), all(fit$mu >= 0),
              isTRUE(fit$metadata$converged), identical(fit$metadata$method, m))
    md <- fit$metadata
    if (m %in% c("pnar", "ridge", "lasso")) {
      size <- switch(d$app, divvy = 72L, pems = 192L, chicago = 8L)
      val <- utils::tail(d$tr, size)
      stopifnot(all(md$validation_rows == range(val)),
                md$validation_n == sum(d$quality[val, , drop = FALSE]),
                identical(which.min(md$tuning$mae), which(md$tuning$selected)))
      if (m == "pnar") {
        stopifnot(identical(md$selected, md$tuning$method[md$tuning$selected]),
                  identical(fit$mu, result[[md$selected]]$mu))
      } else {
        stopifnot(md$max_kkt <= 1e-4, md$penalty == md$tuning$penalty[md$tuning$selected],
                  nrow(md$tuning) == if (profile == "smoke") 3L else 13L)
      }
    }
    if (startsWith(m, "pnar") && m != "pnar")
      stopifnot(identical(md$offsets, as.integer(names(d$lag_counts))[seq_len(as.integer(substr(m, 5L, 5L)))]))
  }
  result
}
