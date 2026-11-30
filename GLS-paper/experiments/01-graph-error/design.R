# Graph error with a common one-step lag and site-specific numbers of true parents.
study1_design_version <- "variable-neighbors-lag1-v1"

study1_lag1_panel <- function(scenario, profile, seed) {
  fields <- strsplit(scenario, "-", fixed = TRUE)[[1L]]
  ntrain <- as.integer(sub("^T", "", fields[1L]))
  fraction <- as.integer(sub("^error", "", fields[2L])) / 100
  k <- if (profile == "smoke") 10L else 20L
  sizes <- if (profile == "smoke") c(if (ntrain == 100L) 28L else 40L, 12L, 16L) else
    c(ntrain, 100L, 200L)
  split <- panel_split(sizes)
  site <- seq_len(k)
  set.seed(seed)
  blocks <- sample.int(5L, k, replace = TRUE)
  probability <- ifelse(outer(blocks, blocks, "=="), k^(-0.3), 1/k)
  # Require the realized indegrees to vary before drawing any count outcomes.
  repeat {
    A <- matrix(as.numeric(runif(k*k) < probability), k)
    diag(A) <- 0
    degree <- rowSums(A)
    if (length(unique(degree)) > 1L) break
  }
  truth <- network_graph(A)
  # Rows index targets. A site with d parents receives coefficient 0.30/d
  # from each parent at the preceding time step. Isolates use only their own lag.
  W <- truth$W
  B <- 0.2*diag(k) + 0.3*W
  site_truth <- data.frame(site = site, block = blocks, true_degree = degree)
  chol_R <- chol(0.5 ^ abs(outer(site, site, "-")))
  n <- sum(sizes)
  burn <- 100L
  Y <- mu <- matrix(0, n + burn, k)
  lag1 <- rep(1, k)
  for (t in seq_len(nrow(Y))) {
    mu[t, ] <- exp(0.2 + B %*% log1p(lag1))
    lag1 <- Y[t, ] <- copula_poisson(mu[t, ], chol_R)
  }
  keep <- burn + seq_len(n)
  set.seed(seed + 17L)
  supplied <- swap_graph(A, fraction)
  list(Y = Y[keep, ], lambda = mu[keep, ], pre_history = Y[c(burn-1L, burn), ],
       graph = network_graph(supplied), covariates = matrix(0, n, 0L), split = split,
       base = B, modulation = 0*W, factor = numeric(n),
       generating_scale = rep(1, k), true_A = A, site_truth = site_truth,
       graph_error = sum(A == 1 & supplied == 0) / sum(A), requested_error = fraction,
       design_version = study1_design_version)
}

experiment_catalog[["01-graph-error"]]$generator <- study1_lag1_panel
study1_experiment_runner <- run_experiment
run_experiment <- function(case, action, args, source_dir = NULL, runtime = NULL, ...) {
  if (case == "01-graph-error" && action == "compare") {
    options <- cli_options(args)
    if ("output" %in% names(options)) {
      path <- file.path(path.expand(options[["output"]]), case, "config.rds")
      if (file.exists(path)) {
        version <- readRDS(path)$runtime$study1_design$version
        label <- if (is.null(version)) "archived one-lag PNAR" else switch(version,
          `variable-neighbors-lag2-v1` = "archived mixed-lag PNAR (variable-neighbors-lag2-v1)",
          `variable-neighbors-lag1-v1` = "variable indegree, common lag one (variable-neighbors-lag1-v1)",
          version)
        message("Study 1 data design: ", label)
      }
    }
  }
  if (case == "01-graph-error" && action %in% c("generate", "fit")) {
    if (is.null(source_dir)) source_dir <- dirname(normalizePath(workflow_file))
    # Existing runners already bind the runtime to the saved study and fit ID.
    # Record the generator and its shared graph/copula helpers in that identity.
    files <- c("designs.R", "01-graph-error/design.R")
    design <- list(version = study1_design_version, files = experiment_source_digest(source_dir, files))
    if (anyNA(design$files)) stop("Missing Study 1 generator source")
    options <- cli_options(args)
    data <- if ("data-root" %in% names(options)) options[["data-root"]] else options["output"]
    if (length(data) && !is.na(data)) {
      config_file <- file.path(path.expand(data), case, "config.rds")
      if (file.exists(config_file) && !identical(readRDS(config_file)$runtime$study1_design, design))
        stop("Study 1 uses a different generation design. Generate fresh panels in a new data directory.")
    }
    if (is.null(runtime)) runtime <- experiment_runtime()
    runtime$study1_design <- design
  }
  study1_experiment_runner(case, action, args, source_dir = source_dir, runtime = runtime, ...)
}
