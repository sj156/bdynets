# Regression checks on the actual registered generator and the frozen data boundary.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
shared <- dirname(dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE))))
for (file in c("designs.R", "methods.R", "workflow.R")) source(file.path(shared, file))
generate <- experiment_catalog[["01-graph-error"]]$generator
stopifnot(identical(experiment_catalog[["02-sparse-grid"]]$generator, sparse_grid_panel),
          identical(experiment_catalog[["03-surges"]]$generator, surge_panel))

check_panel <- function(panel) {
  A <- panel$true_A
  degree <- rowSums(A)
  W <- A / pmax(1, degree)
  B <- diag(0.2, nrow(A)) + 0.3*W
  stopifnot(identical(panel$design_version, "variable-neighbors-lag1-v1"),
            length(unique(degree)) > 1L, identical(panel$site_truth$true_degree, degree),
            is.null(panel$base_lag2), is.null(panel$site_truth$true_lag_order),
            !any(c("lag1-sites", "lag2-sites") %in% names(panel$windows)),
            identical(nrow(panel$pre_history), 2L), isTRUE(all.equal(panel$base, B)),
            all(rowSums(panel$graph$A) == degree), all(colSums(panel$graph$A) == colSums(A)),
            identical(panel$graph_error, sum(A == 1 & panel$graph$A == 0) / sum(A)))
  observed <- rbind(panel$pre_history, panel$Y)
  rows <- seq_len(nrow(panel$Y))
  log_intensity <- 0.2 + log1p(observed[rows + 1L, ]) %*% t(B)
  stopifnot(max(abs(log_intensity - log(panel$lambda))) < 1e-12)
}
for (training in c("T100", "T200")) {
  panels <- lapply(c("error0", "error25", "error50"), function(error)
    generate(paste(training, error, sep="-"), "smoke", 200829L))
  lapply(panels, check_panel)
  invariant <- c("Y", "lambda", "true_A", "pre_history", "split", "base", "site_truth")
  stopifnot(all(vapply(panels, function(panel) identical(panel[invariant], panels[[1L]][invariant]), logical(1))),
            identical(panels[[1L]]$graph_error, 0), panels[[3L]]$graph_error > 0)
}
check_panel(generate("T100-error50", "pilot", 200830L))

# Either historical design may be stored separately from the fit output.
# A forward fit must detect it before it writes or reuses any method jobs.
check_legacy_root <- function(version) {
  root <- tempfile("study1-old-")
  fits <- tempfile("study1-new-")
  case <- "01-graph-error"
  dir.create(file.path(root, case), recursive = TRUE)
  on.exit(unlink(c(root, fits), recursive = TRUE))
  config <- list(runtime = if (is.null(version)) list() else list(study1_design = list(version = version)))
  saveRDS(config, file.path(root, case, "config.rds"))
  for (action in c("generate", "fit")) {
    flags <- c(paste0("--output=", fits), paste0("--data-root=", root), "--profile=smoke")
    error <- tryCatch(run_experiment(case, action, flags, source_dir = shared), error = identity)
    stopifnot(inherits(error, "error"), grepl("different generation design", conditionMessage(error)),
              !dir.exists(fits))
  }
}
check_legacy_root(NULL)
check_legacy_root("variable-neighbors-lag2-v1")
cat("Study 1 common lag, heterogeneous degree, paired panels and archived-design guards passed.\n")
