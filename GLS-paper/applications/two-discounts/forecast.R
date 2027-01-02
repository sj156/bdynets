# Reuse the existing block writer, verification and disk-backed score tiling.
# Keep these bindings private so the archived scoring convention is unchanged.
.forecast_engine <- local({
  legacy <- file.path(root, "..", "four-models")
  for (script in c("diagnostics.R", "stream.R", "metrics.R"))
    sys.source(file.path(legacy, script), envir = environment())

  # For a stand-alone analysis the diagnostics index may not exist. In that
  # case read only the scalar histories to check the sizes returned by predict.
  indexed_size <- .study_nb_lookup
  .study_nb_lookup <- function(f, folder, ids) {
    if (file.exists(file.path(folder, "diagnostics", "nb-index.rds")))
      return(indexed_size(f, folder, ids))
    pars <- bdynets:::.agls_pars(f)
    unlist(lapply(pars, function(x) x[, "nb_size"]), use.names = FALSE)[ids]
  }

  # Empirical CRPS = A - B/D^2, where A averages absolute deviations from
  # truth and B sums the pairwise distances over unordered pairs. The pilot
  # convention uses A - B/(D*(D-1)). Keep the original intervals and NLPD.
  empirical_scores <- dist_scores
  dist_scores <- function(y, v, lambda = NULL, size = NULL) {
    scores <- empirical_scores(y, v, lambda, size)
    adjusted <- scores$CRPS + (scores$CRPS - rowMeans(abs(v - y))) / (ncol(v) - 1)
    stopifnot(all(is.finite(adjusted)), all(adjusted >= -1e-9))
    scores$CRPS <- pmax(adjusted, 0)
    scores
  }
  environment()
})

# Draw separate ribbons for each workday so no line crosses a missing weekend.
.rolling_plot <- function(x, cfg, path) {
  monthly <- inherits(x$date, "Date") || all(nchar(as.character(x$date)) == 10L)
  days <- as.Date(substr(as.character(x$date), 1L, 10L))
  day <- match(days, unique(days))
  divvy <- !monthly && max(tabulate(day)) == 8L
  page <- if (monthly) rep(1L, nrow(x)) else if (divvy) (day - 1L) %/% 5L else day
  rows <- min(3L, length(unique(page)))
  name <- if (monthly) "Chicago monthly burglaries" else if (divvy)
    "Divvy trips per three hours" else "PeMS vehicles per 15 minutes at eligible detectors"
  label <- paste(if (cfg$likelihood == "nb") "NB" else "Poisson", cfg$matched)
  ink <- "#182E40"
  teal <- "#007E80"
  shade <- "#BDE4E8"
  orange <- "#C1481D"
  grDevices::pdf(path, width = 11, height = 1.4 + 3.2 * rows, useDingbats = FALSE)
  on.exit(grDevices::dev.off())
  par(mfrow = c(rows, 1L), mar = c(2.6, 4.3, 2.3, 1.7), oma = c(0.5, 0, 4.2, 0),
      col.axis = ink, col.main = ink, las = 1, mgp = c(2, .6, 0), tcl = -.2)
  blocks <- split(seq_len(nrow(x)), page)
  for (b in seq_along(blocks)) {
    i <- blocks[[b]]
    y <- x[i, ]
    t <- seq_along(i)
    plot(t, y$mean, type = "n", axes = FALSE, xlab = "", ylab = "",
         ylim = range(y$lo, y$hi, y$observed, y$mean))
    abline(h = axTicks(2), col = "#E3EBEF")
    axis(2, col = NA, col.ticks = NA)
    if (monthly) {
      axis(1, at = t, labels = format(days[i], "%b"), col = NA)
    } else if (divvy) {
      ticks <- which(substr(y$date, 12, 13) %in% c("06", "12", "18"))
      axis(1, at = ticks, labels = substr(y$date[ticks], 12, 13), col = NA)
      for (u in split(t, day[i]))
        mtext(format(days[i[u[1L]]], "%d %b"), 1, line = 1.7, at = mean(u), cex = .76)
    } else {
      ticks <- seq.int(1, nrow(y), 12)
      axis(1, at = ticks, labels = substr(y$date[ticks], 12, 16), col = NA)
    }
    for (u in if (monthly) list(t) else split(t, day[i])) {
      polygon(c(u, rev(u)), c(y$lo[u], rev(y$hi[u])), col = shade, border = NA)
      lines(u, y$mean[u], lwd = 2.5, col = teal)
      lines(u, y$observed[u], col = ink, lwd = 1.3)
      points(u, y$observed[u], col = ink, pch = 16, cex = if (monthly) .9 else .5)
    }
    outside <- y$observed < y$lo | y$observed > y$hi
    points(t[outside], y$observed[outside], pch = 18, col = orange, cex = 1.2)
    span <- unique(range(days[i]))
    if (monthly) span <- format(span, "%b %Y")
    title(paste(span, collapse = "  to  "), adj = 0, line = .5)
    title(sprintf("Inside interval   %d / %d", sum(!outside), length(i)), adj = 1, line = .5)
    if ((b - 1L) %% rows == 0L) {
      mtext(paste(name, label, sep = "    /    "), 3, outer = TRUE,
            line = 2.3, col = ink, font = 2, cex = 1.22)
      legend("top", inset = c(0, if (monthly) -.28 else -.19),
             cex = if (monthly) 1 else 1.35, xpd = NA, horiz = TRUE, bty = "n",
             legend = c("Observed total", "One-step mean", "95% predictive interval", "Outside interval"),
             lwd = c(1.3, 2.5, 9, NA), pch = c(16, NA, NA, 18),
             col = c(ink, teal, shade, orange))
    }
  }
}

.forecast_files <- function(pr) {
  c("prediction.rds", "rolling.csv", "individual.csv", "rolling.pdf",
    paste0(pr$chunks, ".receipt"))
}

.forecast_hashes <- function(pr, folder) {
  paths <- .forecast_files(pr)
  setNames(vapply(file.path(folder, paths), .forecast_engine$.forecast_sha,
                   character(1), USE.NAMES = FALSE), paths)
}

verify_forecast <- function(folder) {
  hashes <- readRDS(file.path(folder, "forecast.receipt"))
  pr <- readRDS(file.path(folder, "prediction.rds"))
  if (!identical(hashes, .forecast_hashes(pr, folder)))
    stop("Damaged forecast outputs in ", folder)
  .forecast_engine$verify_chunks(pr, folder)
}

run_forecast <- function(f, d, ids, seed, workers, folder) {
  stopifnot(identical(dim(f$Y), dim(d$Y)), all(f$Y == d$Y),
            length(d$dates) == nrow(d$Y), !anyNA(d$dates[d$te]),
            is.logical(d$mask), !anyNA(d$mask), all(rowSums(d$mask) > 0),
            identical(dim(d$mask), c(length(d$te), ncol(d$Y))))
  d$time <- d$dates
  pr <- .forecast_engine$predict_study(f, d, ids, seed, workers, folder,
            version = list("two-discounts-v1", f$graph$precision, d$mask, d$dates))
  .forecast_engine$.forecast_write(pr, file.path(folder, "prediction.rds"))
  summary <- .forecast_engine$posterior_scores(d, pr, folder, workers)
  s <- summary$metrics
  z <- summary$totals
  rolling <- data.frame(date = z$time, eligible = z$n, observed = z$observed, mean = z$mean,
                        median = z$median, lo = z$lower, hi = z$upper, crps = z$CRPS,
                        inside = z$cover, width = z$upper - z$lower, is95 = z$IS95)
  pos <- which(d$mask, arr.ind = TRUE)
  point <- summary$point[as.vector(d$mask), ]
  observed <- d$Y[d$te, , drop = FALSE][d$mask]
  individual <- data.frame(date = rolling$date[pos[,1L]], series = f$series[pos[,2L]],
            observed = observed, mean = pr$mean[d$mask], median = point$median,
            lo = point$lower, hi = point$upper, crps = point$CRPS, nlpd = point$NLPD,
            inside = point$cover, width = point$upper - point$lower, is95 = point$IS95)
  e <- individual$mean - observed
  total <- rolling$mean - rolling$observed
  ans <- data.frame(n = length(e), origins = length(total), draws = length(ids),
    cell_mae = mean(abs(e)), cell_rmse = sqrt(mean(e^2)), cell_bias = mean(e),
    cell_median_mae = s[["median_MAE"]], cell_crps = s[["CRPS"]], cell_nlpd = s[["NLPD"]],
    cell_cov95 = s[["coverage"]], cell_width95 = s[["width"]], cell_is95 = s[["IS95"]],
    total_mae = mean(abs(total)), total_rmse = sqrt(mean(total^2)), total_bias = mean(total),
    total_crps = s[["total_CRPS"]], total_cov95 = s[["total_coverage"]],
    total_width95 = s[["total_width"]], total_is95 = s[["total_IS95"]])
  stopifnot(all(is.finite(as.matrix(ans))))
  # Aggregate files can be reproduced from verified blocks after interruption.
  write.csv(rolling, file.path(folder, "rolling.csv"), row.names = FALSE)
  write.csv(individual, file.path(folder, "individual.csv"), row.names = FALSE)
  .rolling_plot(rolling, f$control, file.path(folder, "rolling.pdf"))
  saveRDS(.forecast_hashes(pr, folder), file.path(folder, "forecast.receipt"))
  ans
}
