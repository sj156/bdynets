# Inspect the real fit controls without running a production-length MCMC.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
shared <- dirname(dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE))))
for (file in c("designs.R", "methods.R", "workflow.R")) source(file.path(shared, file))
check_schedule <- function() {
  case <- "01-graph-error"
  spec <- experiment_catalog[[case]]
  panel <- spec$generator("T50-error0", "smoke", 12345L)
  root <- tempfile("study1-schedules-")
  on.exit(unlink(root, recursive = TRUE))
  signature <- study1_discount_identity(shared, spec, list(), "study.R")
  previous <- study1_native_neural_identity(shared, spec, list(), "study.R")
  for (profile in c("smoke", "pilot", "full")) {
    expected <- if (profile == "smoke") c(4L, 16L, 8L, 1L) else if (profile == "pilot") c(4L, 15000L, 5000L, 1L) else c(4L, 17000L, 2000L, 1L)
    for (method in spec$arms$gls) {
      out <- file.path(root, case, "T50-error0", "rep-00001", method)
      dir.create(out, recursive = TRUE, showWarnings = FALSE)
      id <- signature(method, profile, 123L, list(), out)
      old <- previous(method, profile, 123L, list(), out)
      stopifnot(!identical(id$id, old$id),
                isTRUE(id$details$dss_keep_own), isTRUE(id$details$global_scale_interweave),
                isTRUE(id$details$global_scale_transport))
      settings <- testthat::with_mocked_bindings(
        tryCatch(study1_fit_neighbors(method, panel, profile, 123L, out, 1L, 100L,
                                     100L, FALSE, id$id, case),
                 capture_control = function(e) e$control),
        gls_fit_general = function(..., control)
          stop(errorCondition("Intercept the production fit.", class = "capture_control", control = control)),
        .package = "bdynets")
      control <- settings[c("n_chains", "n_iter", "burn_mcmc", "thin")]
      stopifnot(identical(unname(unlist(control)), expected),
                isTRUE(settings$global_scale_interweave), isTRUE(settings$global_scale_transport))
      if (profile != "smoke") {
        kept <- (control$n_iter - control$burn_mcmc) %/% control$thin
        stopifnot(identical(id$details$chain_schedule, control),
                  kept == (if (profile=="pilot") 10000L else 15000L),
                  identical(settings$nb_size_prior,bdynets:::.gls_launcher_prior()))
      }
    }
    stopifnot(identical(signature("pooled-pnar", profile, 123L, list(), root),
                        previous("pooled-pnar", profile, 123L, list(), root)))
  }
}
check_schedule()
cat("Study 1 fit controls and method identities passed for smoke, pilot and full.\n")
