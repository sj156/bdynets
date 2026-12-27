args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
here <- if (length(script)) dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE))) else getwd()
source(file.path(here, "fit_panel.R"))

fit_grid <- function(input_path, directory, method, profile = "formal", tau = "learn") {
  method <- match.arg(method, c("static_physical", "dynamic_constant", "dynamic_physical",
                                "adaptive_static_physical", "adaptive_dynamic_constant", "adaptive_dynamic_physical"))
  adaptive <- startsWith(method, "adaptive_")
  design <- sub("^adaptive_", "", method)
  profile <- match.arg(profile, c("formal", "smoke"))
  learn <- identical(tau, "learn")
  fixed <- if (learn) 1 else as.numeric(tau)
  stopifnot(length(fixed) == 1L, is.finite(fixed^2), fixed > 0, fixed^2 > 0)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  directory <- normalizePath(directory, winslash = "/")
  lock <- filelock::lock(file.path(directory, "fit.lock"), timeout = 0)
  if (is.null(lock)) stop("Run directory in use: ", directory)
  on.exit(filelock::unlock(lock))
  Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
  input <- readRDS(input_path)
  stopifnot(ncol(input$Y) == 24L, ncol(input$covariates) == 4L,
    nrow(input$Y) == nrow(input$covariates),
    identical(as.integer(unlist(input$split)), seq_len(nrow(input$Y))))
  pairs <- bdynets::gls_all_pairs(input$graph)
  stopifnot(nrow(pairs) == 576L, identical(pairs[c("target","source")], input$pairs[c("target","source")]))
  cfg <- bdynets::gls_study_control("full", backend="cpp", selection=bdynets:::.gls_launcher_selection(), nb_size_prior=bdynets:::.gls_launcher_prior(), dss_weight="fisher",
    seed = input$metadata$seed, factor_dim = 1L,
    n_total = nrow(input$Y), train_fraction = length(input$split$train)/nrow(input$Y),
    validation_fraction = length(input$split$validation)/nrow(input$Y), fitted_fourier_order = 2L,
    n_chains = if (profile == "formal") 4L else 3L,
    n_iter = if (profile == "formal") 15000L else 40L,
    burn_mcmc = if (profile == "formal") 5000L else 20L, thin = 1L,
    parallel_chains = TRUE, progress_every = if (profile == "formal") 100L else 10L,
    graph_laplace_rho0 = 0.9, shrinkage_spec = if (learn) "learned_dictionary" else "graph_laplace_fixed_tau",
    fixed_tau = fixed, dss_predictive_tolerance = .007, dss_max_draws = 600L,
    dss_validation_draws = 150L, dss_n_lambda = 100L, predictive_draws = 600L)
  if (adaptive) {
    cfg$baseline_pooling <- bdynets::gls_study_control("smoke", baseline_pooling="adaptive")$baseline_pooling
  }
  static <- design == "static_physical"
  adapter <- if (static) file.path(here, "grid_static_kernel.R") else file.path(here, "study_rank_one.R")
  features <- if (design == "dynamic_constant") matrix(numeric(), nrow(pairs), 0L) else
    study_function(".gls_study_make_graph_laplace_feature")(input$graph, pairs, cfg$graph_laplace_rho0)
  stopifnot(file.exists(adapter))
  settings <- list(input_md5 = unname(tools::md5sum(input_path)), method = method, profile = profile,
    temporal_rank = if (static) 0L else 1L, control = cfg,
    package_version = as.character(packageVersion("bdynets")), adapter_md5 = unname(tools::md5sum(adapter)))
  settings_path <- file.path(directory, "settings.rds")
  if (file.exists(settings_path)) {
    if (!identical(settings, readRDS(settings_path))) stop("Saved settings differ in ", directory)
  } else write_result(settings, settings_path)
  output <- file.path(directory, "fit.rds")
  if (file.exists(output)) return(invisible(output))
  message("Starting ", method, " with ", nrow(pairs), " candidate pairs and ",
    cfg$n_chains, " chains of ", cfg$n_iter, " iterations.")
  start <- proc.time()[["elapsed"]]
  fit <- fit_panel(input, cfg, features, pairs, directory, adapter)
  fit$method <- method
  fit$temporal_rank <- settings$temporal_rank
  fit$input_md5 <- settings$input_md5
  fit$elapsed_seconds <- proc.time()[["elapsed"]] - start
  write_result(fit, output)
  message("Saved ", output, " in ", round(fit$elapsed_seconds, 1), " seconds.")
  invisible(output)
}

if (sys.nframe() == 0L) {
  if (!length(args) %in% 3:5) stop("Rscript fit_grid.R <input.rds> <fit-directory> <static_physical|dynamic_constant|dynamic_physical> [formal|smoke] [learn|fixed-tau]")
  do.call(fit_grid, as.list(args))
}
