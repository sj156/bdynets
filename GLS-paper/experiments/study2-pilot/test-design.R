# Rscript --vanilla GLS-paper/experiments/study2-pilot/test-design.R [paired-panel/scripts]
# This is an in-memory check of all pilot panels. It does not fit a model.
test_pilot_design <- function(scripts) {
  grid <- new.env()
  sys.source(file.path(scripts, "generate_grid.R"), envir = grid)
  sys.source(file.path(scripts, "grid_recovery.R"), envir = grid)
  allocation <- rbind(static = c(20, 0, 0), complete = c(0, 0, 20),
                      partial = c(5, 5, 10), disjoint = c(10, 10, 0))
  colnames(allocation) <- c("persistent", "dynamic", "both")
  by_hop <- c("one-hop" = 8L, "two-hop" = 8L, "far/unreachable" = 4L)
  split <- list(train = 1:720, validation = 721:900, test = 901:1800)
  tr <- split$train
  seeds <- noise_seeds <- integer(10L)
  peak_radius <- peak_count <- peak_error <- 0
  for (i in 1:10) {
    set.seed(i)
    caller_seed <- .Random.seed
    panels <- pilot_panels(i, scripts)
    stopifnot(identical(.Random.seed, caller_seed), identical(names(panels), rownames(allocation)))
    set.seed(i + 200L)
    stopifnot(identical(panels, pilot_panels(i, scripts)))
    ref <- panels$static
    seeds[i] <- ref$metadata$seed
    noise_seeds[i] <- ref$metadata$final_noise_seed
    noise <- grid$grid_noise(noise_seeds[i])
    p <- ref$pairs
    at <- as.matrix(p[c("target", "source")])
    self <- p$target == p$source
    cross <- ref$truth_type == "persistent"
    stopifnot(identical(p, bdynets::gls_all_pairs(ref$graph)), sum(self) == 24L,
              sum(cross) == 20L, !any(self & cross))
    for (case in names(panels)) {
      z <- panels[[case]]
      g <- z$generator
      m <- z$metadata
      type <- z$truth_type
      stopifnot(identical(z$case_id, case), identical(z$signal, .15),
                identical(m$replicate, i), identical(m$seed, seeds[i]),
                identical(m$final_noise_seed, noise_seeds[i]),
                identical(z$split, split), identical(z$pairs, p),
                identical(z$graph, ref$graph), identical(z$covariates, ref$covariates),
                identical(z$pre_history, ref$pre_history),
                identical(g[setdiff(names(g), c("B", "L"))],
                          ref$generator[setdiff(names(g), c("B", "L"))]),
                identical(dim(z$Y), c(1800L, 24L)), identical(dim(z$truth_theta), c(576L, 1800L)),
                identical(dim(z$truth_lambda), dim(z$Y)), all(is.finite(z$truth_lambda)),
                all(z$truth_lambda > 0 & z$truth_lambda <= 1e5), m$lag_radius_bound < 1,
                all(z$pre_history == qpois(noise$initial, g$means)),
                all(z$Y == qpois(noise$u, z$truth_lambda)))
      peak_radius <- max(peak_radius, m$lag_radius_bound)
      peak_count <- max(peak_count, z$Y)
      stopifnot(length(type) == 576L, all((type == "self") == self),
                all((type == "inactive") == !(self | cross)), sum(type == "inactive") == 532L)
      for (hop in names(by_hop)) {
        types <- type[cross & p$pair_class == hop]
        counts <- table(factor(types, levels = colnames(allocation)))
        stopifnot(length(types) == by_hop[hop], all(counts == allocation[case, ] * by_hop[hop]/20))
      }
      # Confirm component assignments and signs without relying on the type labels.
      B <- g$B[at]
      L <- g$L[at]
      stopifnot(all((B != 0) == (type %in% c("self", "persistent", "both"))),
                all((L != 0) == (type %in% c("dynamic", "both"))),
                identical(diag(g$B), diag(ref$generator$B)),
                all(sign(B[B != 0]) == sign(ref$generator$B[at][B != 0])),
                all(sign(L[L != 0]) == sign(panels$complete$generator$L[at][L != 0])),
                abs(mean(g$factor[tr])) < 1e-12, abs(mean(g$factor[tr]^2) - 1) < 1e-12,
                abs(sum(L^2) - if (case == "static") 0 else 10 * .15^2) < 1e-12)
      # Verify the scale conversion over all times and independently reconstruct
      # log intensities with the exact training-only lag transformation.
      raw <- log1p(rbind(z$pre_history, head(z$Y, -1L)))
      center <- colMeans(raw[tr, ])
      scale <- apply(raw[tr, ], 2L, sd)
      X <- sweep(sweep(raw, 2L, center), 2L, scale, "/")
      theta <- z$truth_theta * (g$scale/scale[p$source])
      stopifnot(max(abs(center - m$train_center)) < 1e-12, max(abs(scale - m$train_scale)) < 1e-12,
                max(abs(theta - B - outer(L, g$factor))) < 1e-12,
                max(abs(sqrt(rowMeans(theta[cross, tr]^2)) - .15)) < 1e-12)
      eta <- z$truth_baseline
      for (a in seq_len(ncol(X))) {
        ii <- which(p$target == a)
        eta[, a] <- eta[, a] + rowSums(X[, p$source[ii]] * t(z$truth_theta[ii, ]))
      }
      peak_error <- max(peak_error, abs(eta - log(z$truth_lambda)))
      stopifnot(peak_error < 1e-10)
      # A perfect training path should give zero error in the paired-grid scorer.
      exact <- z$truth_theta[, tr]
      check <- grid$grid_recovery(z, list(theta = exact, amplitude = sqrt(rowMeans(exact^2))),
                                  list(oracle = rep(1, nrow(p))), list(oracle = self | cross))
      stopifnot(all(check$recovery$trajectory_RMSE == 0),
                check$recovery$F1[check$recovery$group == "cross"] == 1)
    }
  }
  stopifnot(!anyDuplicated(c(seeds, noise_seeds)))
  message(sprintf(paste("Verified 40 panels. Largest lag radius bound %.4f, maximum count %d,",
                        "maximum log-intensity error %.3g."), peak_radius, peak_count, peak_error))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (length(args) > 1L) stop("Supply at most one path to the paired-panel scripts.")
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))
  source(file.path(here, "design.R"))
  scripts <- if (length(args)) args[1L] else
    file.path(here, "..", "directed-grid", "paired-panel", "scripts")
  test_pilot_design(normalizePath(scripts, mustWork = TRUE))
}
