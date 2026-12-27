# Synthetic adapter checks only. No launcher, external data or study outputs.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
here <- dirname(dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE))))
scripts <- file.path(here, "directed-grid", "paired-panel", "scripts")
ns <- asNamespace("bdynets")
rolling <- new.env()
sys.source(file.path(scripts, "grid_forecast.R"), rolling)
set.seed(674)
n <- 24L
k <- 8L
tr <- 1:18
Y <- matrix(1 + rpois(n*k, 6), n)
X <- scale(log1p(rbind(6, Y[-n,]))) / 2
Q <- cbind(sin(1:n), cos(1:n))
check <- function(prior, static) {
  cfg <- bdynets::gls_study_control("smoke", nb_size_prior = prior, backend = "cpp",
    baseline_pooling = if (identical(prior, "epinow2")) "adaptive" else "independent",
    n_iter = 10L, burn_mcmc = 4L, startup_min_static_accepts = 0L,
    startup_min_static_acceptance = 0, progress_every = 100L)
  design <- bdynets::gls_study_design(cfg)
  env <- new.env()
  sys.source(file.path(scripts, if (static) "grid_static_kernel.R" else "study_rank_one.R"), env)
  kernel <- env$grid_study_chain_kernel()
  if (!static) stopifnot(identical(kernel, ns$.gls_study_fit_chain))
  run <- function(f, store = NULL) f(Y[tr,], X[tr,], Q[tr,], design$pairs,
    design$affinity_features, colMeans(Y[tr,]), .1, 1L, cfg, store)
  fit <- run(kernel)
  folder <- tempfile("test-grid-")
  on.exit(unlink(folder, recursive = TRUE))
  store <- function(resume) ns$.gls_checkpoint_store(folder, NULL, 2L, 3L,
    resume, list(control = cfg, static = static))
  # Interrupt a checkpoint after a partial chunk, then rebuild the size cache.
  interrupted <- kernel
  hook <- new.env(parent = environment(kernel))
  hook$.gls_study_checkpoint <- function(resume, iteration, names, frame, result = NULL) {
    ns$.gls_study_checkpoint(resume, iteration, names, frame, result)
    if (iteration == 6L) stop("intentional interruption")
  }
  environment(interrupted) <- hook
  msg <- tryCatch(run(interrupted, store(FALSE)), error = conditionMessage)
  stopifnot(identical(msg, "intentional interruption"))
  restart <- store(TRUE)
  restored <- ns$.gls_read_chain_draws(run(kernel, restart), restart$path, cfg)
  stopifnot(length(restored) > 0, is.null(restored$nb_size) == is.null(prior))
  for (name in names(restored)) stopifnot(identical(restored[[name]], fit[[name]]))
  # Assemble two chains for scoring on this synthetic fixture only.
  cfg$n_chains <- 2L
  cfg$dss_predictive_tolerance <- .007
  second <- kernel(Y[tr,], X[tr,], Q[tr,], design$pairs, design$affinity_features,
                   colMeans(Y[tr,]), .1, 2L, cfg)
  fit <- ns$.gls_study_combine_chains(list(fit,second),design$pairs,design$affinity_features,cfg)
  class(fit) <- "gls_study_fit"
  fit$signal <- .1
  fit$method <- if (static) "static_physical" else "dynamic_physical"
  fit$X <- X
  fit$Y <- Y
  fit$covariates <- Q
  fit$pairs <- design$pairs
  fit$control <- cfg
  fit$split <- list(train = tr, validation = 19:21, test = 22:24)
  fit$train_rows <- tr
  sys.source(file.path(scripts, "score_grid.R"), env)
  input <- list(Y=Y, split=fit$split, covariates=Q, pairs=fit$pairs, signal=.1,
    case_id="fixture", truth_lambda=Y, truth_theta=matrix(0,nrow(fit$pairs),n))
  input$truth_theta[1,] <- .02
  scored <- env$grid_score_fit(input,fit,scripts)
  stopifnot(identical(names(scored$predictions),"continuous"),
    is.null(scored$path), is.null(scored$validation_time_loss),
    identical(scored$pair_recovery$selected, colMeans(fit$amplitude > .01) > .5),
    all(scored$scales$continuous == 1))
  fit$control$selection <- "dss"
  optional <- env$grid_score_fit(input,fit,scripts)
  stopifnot("paired_1se" %in% optional$scores$summary, nrow(optional$path)>0,
    identical(scored$predictions$continuous, optional$predictions$continuous))
  ids <- c(2L, 4L)
  d <- rep(1, nrow(fit$pairs))
  predict_rates <- rolling$grid_predictor(fit, scripts, rolling, ids, 312L)
  rates <- predict_rates(d)
  stopifnot(identical(dim(rates), c(6L, k, 2L)), all(is.finite(rates)),
            identical(rates, predict_rates(d)))
  if (!static) {
    cfg$backend <- "R"
    for (i in seq_along(ids)) {
      seed <- rolling$grid_forecast_draw_seed(312L, ids[i])
      ref <- ns$.gls_study_rolling_prediction(fit, X, Q, Y, 19:24,
        d = d, draw_ids = ids[i], seed = seed, cfg = cfg)
      stopifnot(isTRUE(all.equal(rates[,,i], ref$lambda[,,1L], tolerance = 1e-8)))
    }
  }
}
for (prior in list(NULL, "kowal", "epinow2")) for (static in c(FALSE, TRUE)) check(prior, static)
message("Synthetic grid restart and forecast checks passed.")
