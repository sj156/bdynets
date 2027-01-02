# All four matched models share the training window, priors on the two
# discounts and forecast draw positions. Vary only the family and RE terms.
panels <- c("chicago", "divvy", "pems")
methods <- c("nb-re", "re", "nb-gls", "gls")
workers <- 8L
forecast_seed <- 1005000L

arguments <- function(args) {
  opt <- list(action = "plan", profile = "staged", panels = paste(panels, collapse = ","),
              methods = paste(methods, collapse = ","), output = "~/bdynets-two-9025",
              storage = NULL, lag_lower = "0.90", level_lower = "0.80")
  if (any(!grepl("^--[a-z-]+=.+$", args))) stop("Use --option=value arguments.")
  keys <- chartr("-", "_", sub("^--([^=]+)=.*$", "\\1", args))
  if (anyDuplicated(keys) || any(!keys %in% names(opt)))
    stop("Unknown or duplicate option. Supported options are ",
         paste(chartr("_", "-", names(opt)), collapse = ", "))
  for (i in seq_along(keys)) opt[[keys[i]]] <- sub("^[^=]+=", "", args[i])
  select <- function(x, choices) {
    ids <- strsplit(x, ",", fixed = TRUE)[[1L]]
    if (!length(ids) || anyDuplicated(ids) || endsWith(x, ",") || any(!ids %in% choices))
      stop("Invalid selection '", x, "'. Choose from ", paste(choices, collapse = ", "))
    ids
  }
  opt$panels <- select(opt$panels, panels)
  opt$methods <- select(opt$methods, methods)
  opt$lag_lower <- as.numeric(opt$lag_lower)
  opt$level_lower <- as.numeric(opt$level_lower)
  stopifnot(opt$action %in% c("plan", "check", "run", "report"),
            opt$profile %in% c("staged", "screen", "smoke", "full"),
            opt$lag_lower %in% c(.90, .40), opt$level_lower %in% c(.80, .40))
  opt$output <- path.expand(opt$output)
  opt$storage <- if (is.null(opt$storage)) opt$output else path.expand(opt$storage)
  opt
}

schedule <- function(opt, data) {
  jobs <- lapply(opt$panels, function(panel) {
    d <- data[[panel]]
    profile <- opt$profile
    if (profile == "staged") profile <- if (panel == "pems") "screen" else "full"
    base <- opt$storage
    parent <- file.path(base, profile, panel)
    if (opt$lag_lower != .90 || opt$level_lower != .80)
      parent <- file.path(parent, sprintf("lag%02.0f-level%02.0f", 100*opt$lag_lower, 100*opt$level_lower))
    # Warmup, retained, forecast sample per chain.
    budget <- switch(profile, full = c(300L, 20000L, 2000L),
                     screen = c(900L, 1500L, 64L), smoke = c(4L, 8L, 2L))
    data.frame(panel, profile, method = opt$methods, chains = workers,
               warmup = budget[1], retained = budget[2], forecasts = workers*budget[3],
               sites = ncol(d$Y), train = length(d$tr), origins = length(d$te),
               valid = sum(d$mask), terms = nrow(d$extra$pairs), calendar = ncol(d$Q),
               lag_lower = opt$lag_lower, level_lower = opt$level_lower,
               checkpoint = if (profile == "smoke") 6L else 100L,
               base, folder = file.path(parent, opt$methods))
  })
  do.call(rbind, jobs)
}

control <- function(job) {
  nb <- startsWith(job$method, "nb-")
  cfg <- bdynets::gls_adaptive_control(
    n_iter = job$warmup + job$retained, burn_mcmc = job$warmup,
    n_chains = workers, seed = 985000L,
    matched = if (job$method %in% c("re", "nb-re")) "RE-GLS" else "GLS",
    likelihood = if (nb) "nb" else "poisson", nb_size_prior = if (nb) "epinow2",
    work_prior = "adaptive", expanded = TRUE, projected_scale = log(2)/qnorm(.975),
    dynamic_shrinkage = FALSE, innovation_reference = NULL, dynamic_loading_scale = .25,
    graph_weighting = TRUE, common_loading_penalty = 1, level_scale = .35,
    level_initial_sd = .10, lag_lower = job$lag_lower, level_lower = job$level_lower,
    progress_every = if (job$profile == "smoke") 0L else 100L)
  grid <- function(lo) seq.int(round(100*lo), 99L)/100
  mass <- function(g) g^18/sum(g^18)
  stopifnot(cfg$thin == 1L, identical(cfg, do.call(bdynets::gls_adaptive_control, cfg)),
            identical(cfg$discount_grid, grid(job$lag_lower)),
            identical(cfg$level_discount, grid(job$level_lower)),
            identical(cfg$discount_prior, mass(cfg$discount_grid)),
            identical(cfg$level_prior, mass(cfg$level_discount)))
  cfg
}

forecast_ids <- function(job) {
  n <- job$retained
  per <- job$forecasts %/% workers
  positions <- 1L + floor((seq_len(per) - .5)*n/per)
  ids <- as.integer(outer(positions, (seq_len(workers) - 1L)*n, "+"))
  stopifnot(length(ids) == job$forecasts, !is.unsorted(ids, strictly = TRUE),
            all(tabulate((ids - 1L) %/% n + 1L, workers) == per))
  ids
}

# Size the saved draws and prediction blocks before compression. The
# diagnostic and scoring scratch files for sequential jobs do not overlap.
storage <- function(jobs, enforce = FALSE) {
  pending <- jobs[!file.exists(file.path(jobs$folder, "receipt.rds")), , drop = FALSE]
  for (base in unique(pending$base)) {
    z <- pending[pending$base == base, ]
    need <- with(z, {
      draws <- as.double(chains)*retained
      saved <- 8*draws*(3*terms + sites*(1 + calendar) + 2*train + 65)
      pred <- 12*as.double(forecasts)*sites*origins +
        8*ceiling(forecasts/(20*chains))*sites*origins*(chains + 2)
      scratch <- pmax(8*draws*(2*terms + 2*train + 50),
                      8*as.double(forecasts)*(2*valid + origins))
      (sum(saved + pred) + max(scratch))/2^30
    })
    status <- system2("df", c("-Pk", shQuote(base)), stdout = TRUE, env = "LC_ALL=C")
    fields <- strsplit(trimws(tail(status, 1L)), "[[:space:]]+")[[1]]
    k <- which(grepl("^[0-9]+%$", fields))[1L]
    free <- as.numeric(fields[k - 1L])/2^20
    if (!is.finite(free)) stop("Cannot determine free space at ", base)
    message(sprintf("%s has %.1f GiB free. Estimated %.2f GiB for %d pending job(s) plus a 12 GiB reserve.",
                    base, free, need, nrow(z)))
    if (free < need + 12) {
      if (enforce) stop("Insufficient space for this model. Free space and resume.")
      warning("Space is tight for the queue. Each job will recheck before fitting.")
    }
  }
}
