grid_shape_schedule <- function(Y, train_rows, cfg) {
  smooth <- pmax(colMeans(Y[train_rows, , drop = FALSE]), 1)
  shape <- numeric(nrow(Y))
  for (t in seq_len(nrow(Y))) {
    q <- stats::quantile(smooth, cfg$r_nb_quantile, type = 8, names = FALSE)
    raw <- ceiling(q / cfg$r_nb_epsilon)
    shape[t] <- min(cfg$r_nb_max, max(cfg$r_nb_min,
      ceiling(raw / cfg$r_nb_round_to) * cfg$r_nb_round_to))
    smooth <- cfg$r_nb_smoothing * smooth + (1 - cfg$r_nb_smoothing) * Y[t, ]
  }
  shape
}

# The stream is indexed only by the base forecast seed and posterior draw.
# Variable RNG consumption by a later observation cannot affect the next draw.
grid_forecast_draw_seed <- function(seed, draw_id) {
  as.integer(1 + ((as.double(seed) - 1 + 104729 * (as.double(draw_id) - 1)) %% 2147483646))
}

grid_reference_symbol <- local({
  checked <- FALSE
  symbol <- NULL
  function() {
    if (!checked) {
      if (exists("grid_study_chain_kernel", mode = "function", inherits = TRUE)) {
        symbol <<- tryCatch(environment(grid_study_chain_kernel())$grid_ref,
          error = function(e) {
            warning("Using the package's R study reference update: ", conditionMessage(e))
            NULL
          })
      }
      checked <<- TRUE
    }
    symbol
  }
})

grid_reference_variances <- function(Y, H, offset, discount, m0, C0, cfg) {
  native <- grid_reference_symbol()
  n <- nrow(Y)
  if (!is.null(native)) {
    settings <- c(discount, cfg$reference_eta_limit, cfg$reference_newton_tolerance,
                  cfg$reference_newton_max_iterations, m0, C0)
    path <- .Call(native, Y, H, offset, as.double(settings))
    return((1 / discount - 1) * path[seq_len(n), 2L])
  }
  reference_step <- getFromNamespace(".gls_study_reference_update_one", "bdynets")
  m <- m0
  C <- matrix(C0, 1L, 1L)
  W <- numeric(n)
  for (t in seq_len(n)) {
    W[t] <- (1 / discount - 1) * C
    next_state <- reference_step(m, C, discount, offset[t, ], matrix(H[t, ], ncol = 1L),
                                 Y[t, ], cfg)
    m <- next_state$m
    C <- next_state$C
  }
  W
}

# Smallest integer k with mean_s P(Pois(lambda_s) <= k) >= 0.5.
predictive_medians <- function(lambda) {
  apply(lambda, c(1L, 2L), function(draws) {
    lower <- 0L
    upper <- max(0, ceiling(max(draws)))
    while (lower < upper) {
      middle <- floor((lower + upper) / 2)
      if (mean(ppois(middle, draws)) >= 0.5) upper <- middle else lower <- middle + 1L
    }
    lower
  })
}

# Shared one-step predictor. The count at time t is used only after its prediction.
grid_native_forecast <- function(here) {
  build <- tempfile("grid-forecast-")
  dir.create(build)
  source_file <- file.path(here, "rolling_grid.c")
  stopifnot(file.copy(source_file, build))
  previous <- setwd(build)
  on.exit(setwd(previous))
  dll <- paste0("rolling_grid", .Platform$dynlib.ext)
  rexec <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "R.exe" else "R")
  if (.Platform$OS.type == "windows" && nzchar(Sys.which("gcc"))) {
    status <- system2("gcc", c("-O2", "-shared", shQuote(paste0("-I", R.home("include"))),
      "rolling_grid.c", shQuote(paste0("-L", dirname(rexec))), "-lR", "-o", dll),
      stdout = "build.log", stderr = "build.log")
  } else {
    status <- system2(rexec, c("CMD", "SHLIB", "rolling_grid.c"), stdout = "build.log",
                      stderr = "build.log")
  }
  if (status != 0L) stop(paste(readLines("build.log"), collapse = "\n"))
  lib <- dyn.load(file.path(build, dll))
  loadNamespace("BayesLogit")
  list(roll = getNativeSymbolInfo("grid_forecast", lib)$address,
       pg = getNativeSymbolInfo("rpg_hybrid", PACKAGE = "BayesLogit",
                                withRegistrationInfo = FALSE)$address)
}

grid_predictor <- function(fit, here, rolling, ids, seed,
                           rows = c(fit$split$validation, fit$split$test)) {
  y <- fit$Y[rows, , drop = FALSE]
  storage.mode(y) <- "double"
  k <- ncol(y)
  n <- nrow(y)
  x <- fit$X[rows, , drop = FALSE]
  q <- fit$covariates[rows, , drop = FALSE]
  cfg <- fit$control
  static <- fit$method %in% c("static_physical","adaptive_static_physical")
  coords <- cbind(fit$pairs$source, fit$pairs$target)
  project <- function(coef) {
    B <- matrix(0, k, k)
    B[coords] <- coef
    x %*% B
  }
  baseline <- lapply(ids, function(s) {
    gamma <- matrix(fit$gamma[s,,,drop = TRUE], nrow = k)
    sweep(q %*% t(gamma), 2L, fit$alpha[s, ], "+")
  })
  if (!static) native <- grid_native_forecast(here)
  if (!static && is.null(fit$nb_size)) {
    shape <- rolling$grid_shape_schedule(fit$Y[seq_len(max(rows)), , drop = FALSE], fit$split$train, cfg)
    if (!is.null(fit$r_nb_t)) stopifnot(identical(as.double(fit$r_nb_t), shape[fit$split$train]))
    rn <- shape[rows]
  }
  function(d) {
    result <- array(NA_real_, c(n, k, length(ids)))
    no_network <- !any(d != 0)
    for (i in seq_along(ids)) {
      s <- ids[i]
      offset <- baseline[[i]]
      if (!no_network) offset <- offset + project(d * fit$theta_bar[s, ])
      if (static || no_network) {
        result[,,i] <- exp(pmin(pmax(offset, cfg$intensity_lower), cfg$intensity_upper))
      } else {
        H <- project(d * fit$L[s,,1L])
        W <- rolling$grid_reference_variances(y, H, offset, fit$discount[s],
          fit$ref_m_T[s, 1L], fit$ref_C_T[s, 1L, 1L], cfg)
        set.seed(rolling$grid_forecast_draw_seed(seed, s))
        result[,,i] <- .Call(native$roll, H, offset, y,
          if (is.null(fit$nb_size)) rn else rep(fit$nb_size[s], n), W,
          c(fit$final_beta[s, 1L], cfg$intensity_lower, cfg$intensity_upper), native$pg)
      }
    }
    result
  }
}
