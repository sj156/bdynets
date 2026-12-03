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
  slope <- if (is.null(panel$neighbor_slope)) 0.75 else panel$neighbor_slope
  B <- diag(0.2, nrow(A)) + slope*sign(panel$base)*A
  stopifnot(identical(panel$design_version, "signed-parents-count80-50-periods-v1"),
            identical(panel$split$train, 1:24), identical(panel$split$validation, 25:30),
            identical(panel$split$test, 31:50), nrow(panel$Y) == 50L,
            all(degree == rep(c(0,2), each=nrow(A)/2)), all(rowSums(sign(panel$base)*A)==0), identical(panel$site_truth$true_degree, degree),
            is.null(panel$base_lag2), is.null(panel$site_truth$true_lag_order),
            !any(c("lag1-sites", "lag2-sites") %in% names(panel$windows)),
            identical(nrow(panel$pre_history), 2L), isTRUE(all.equal(panel$base, B)),
            all(rowSums(panel$graph$A) == degree), all(colSums(panel$graph$A) == colSums(A)),
            identical(panel$graph_error, sum(A == 1 & panel$graph$A == 0) / sum(A)))
  observed <- rbind(panel$pre_history, panel$Y)
  rows <- seq_len(nrow(panel$Y))
  log_intensity <- log(80) + (log1p(observed[rows + 1L, ]) - log(81)) %*% t(B)
  stopifnot(max(abs(log_intensity - log(panel$lambda))) < 1e-12)
}
{
  panels <- lapply(c("error0", "error25"), function(error)
    generate(paste("T50", error, sep="-"), "smoke", 200829L))
  lapply(panels, check_panel)
  invariant <- c("Y", "lambda", "true_A", "pre_history", "split", "base", "site_truth")
  stopifnot(all(vapply(panels, function(panel) identical(panel[invariant], panels[[1L]][invariant]), logical(1))),
            identical(panels[[1L]]$graph_error, 0), panels[[2L]]$graph_error > 0)
}
check_panel(generate("T50-error25", "pilot", 200830L))

strong_name <- "T50-error25-strong"
spec <- experiment_catalog[["01-graph-error"]]
stopifnot(length(study_scenarios(spec, "all")) == 2L,
          !strong_name %in% study_scenarios(spec, "all"),
          strong_name %in% study_scenarios(spec),
          identical(study_scenarios(spec, paste("T50-error25", strong_name, sep = ",")),
                    c("T50-error25", strong_name)))
for (seed in c(800200829L, 800201040L, 1400000000L)) {
  baseline <- generate("T50-error25", "full", seed)
  frozen <- study1_lag1_panel("T50-error25", "full", seed)
  stopifnot(identical(serialize(baseline, NULL), serialize(frozen, NULL)))
  # Using the original slope in the paired replay reproduces every count
  # and intensity, including the initial history of the recorded panel.
  replay <- study1_paired_signal_panel("full", seed, 0.75)
  stopifnot(identical(serialize(replay[names(frozen)], NULL), serialize(frozen, NULL)))
  strong <- generate(strong_name, "full", seed)
  paired <- c("true_A", "graph", "graph_error", "site_truth", "split")
  check_panel(strong)
  stopifnot(identical(strong$scenario, strong_name), identical(strong$neighbor_slope, 1.50),
            identical(strong[paired], baseline[paired]), !identical(strong$Y, baseline$Y),
            !identical(strong$lambda, baseline$lambda), !identical(strong$pre_history, baseline$pre_history),
            identical(strong, generate(strong_name, "full", seed)))
}

# Each strength is a separate condition. The confirmatory 0%-to-50% contrast
# uses just the baseline. A completed stronger panel must not change it.
source(file.path(dirname(shared), "reports", "study1-graph-error.R"))
scenarios <- c("T50-error0", "T50-error50", strong_name)
jobs <- expand.grid(scenario = scenarios, method = c("gls", "gls-restricted"),
                    stringsAsFactors = FALSE)
jobs$replicate <- jobs$seed <- 1L
jobs$status <- "complete"
jobs$graph_error <- c(0, .50, .25)[match(jobs$scenario, scenarios)]
scores <- jobs[c("scenario", "replicate", "method")]
scores$window <- "all"; scores$metric <- "deviance"; scores$cells <- 4000L
scores$value <- c(.9, .7, 2, 1, 1, 1)
both <- study1_graph_error(scores, jobs)
standard <- study1_graph_error(subset(scores, scenario != strong_name),
                               subset(jobs, scenario != strong_name))
stopifnot(identical(both$contrasts, standard$contrasts),
          identical(subset(both$panels, scenario == strong_name)$strength, "strong"),
          isTRUE(all.equal(both$contrasts$change, -.2)))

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
