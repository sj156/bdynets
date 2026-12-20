# Read-only summaries of verified compact results. The independent unit is
# a generated panel, including when a metric summarizes links or chains.
pilot_contrasts <- function() {
  data.frame(
    model = paste0("M", c(2, 4, 6, 5, 6, 3, 4, 6, 6)),
    reference = paste0("M", c(1, 3, 5, 3, 4, 1, 2, 1, 2)),
    comparison = c(rep("graph", 3), rep("sharing", 2), rep("dynamics", 2),
                   "full_vs_static_flat", "full_vs_static_graph")
  )
}

pilot_summarize <- function(x, groups, metrics) {
  # Keep denominators even when some scores are undefined (e.g., AP with
  # no positive class). Never silently average away infinite losses.
  rows <- split(seq_len(nrow(x)), interaction(x[groups], drop = TRUE))
  if (!length(metrics)) return(data.frame(x[FALSE, groups], metric = character(),
    planned = integer(), completed = integer(), finite_n = integer(),
    nonfinite_n = integer(), mean = numeric(), sd = numeric(), se = numeric(),
    status = character()))
  do.call(rbind, lapply(rows, function(ix) {
    ok <- ix[x$status[ix] == "complete"]
    values <- x[ok, metrics, drop = FALSE]
    n <- vapply(values, function(y) sum(is.finite(y)), integer(1))
    avg <- vapply(values, function(y) {
      if (!any(is.finite(y)) || any(is.infinite(y))) NA_real_ else mean(y, na.rm = TRUE)
    }, numeric(1))
    s <- vapply(values, function(y) {
      if (any(is.infinite(y))) NA_real_ else sd(y, na.rm = TRUE)
    }, numeric(1))
    status <- if (length(ok) < length(ix)) "incomplete" else
      ifelse(n == 0L, "unavailable", ifelse(n < length(ok), "nonfinite", "complete"))
    data.frame(x[rep(ix[1L], length(metrics)), groups, drop = FALSE], metric = metrics,
      planned = length(ix), completed = length(ok), finite_n = n, nonfinite_n = length(ok) - n,
      mean = avg, sd = s, se = ifelse(n > 1L, s / sqrt(n), NA_real_),
      status = status, row.names = NULL)
  }))
}

pilot_report <- function(plan, results, output) {
  key <- c("profile", "case_id", "replicate", "model")
  models <- paste0("M", 1:6)
  cases <- c("static", "complete", "partial", "disjoint")
  states <- c("pending", "running", "failed", "complete")
  stopifnot(is.data.frame(plan), nrow(plan) > 0L, is.list(results),
    length(results) == nrow(plan), all(c(key, "status") %in% names(plan)),
    !anyNA(plan[c(key, "status")]), !anyDuplicated(plan[key]),
    length(unique(plan$profile)) == 1L, all(plan$profile %in% c("smoke", "pilot")),
    all(plan$model %in% models), all(plan$case_id %in% cases),
    all(plan$replicate %in% 1:10), all(plan$status %in% states))
  done <- !vapply(results, is.null, logical(1))
  if (any(done != (plan$status == "complete")))
    stop("Only complete jobs must have verified results.")

  jobs <- plan
  jobs$panel_hash <- NA_character_
  jobs$diagnostic_rows <- 0L
  diag_rows <- list()
  metrics <- character()
  for (i in which(done)) {
    r <- results[[i]]
    for (k in key) if (!identical(as.character(r[[k]]), as.character(plan[[k]][i])))
      stop("Result identity mismatch at job ", i, " for ", k)
    stopifnot(is.character(r$panel_hash), length(r$panel_hash) == 1L,
      !is.na(r$panel_hash), nzchar(r$panel_hash), is.data.frame(r$metrics),
      nrow(r$metrics) == 1L, ncol(r$metrics) > 0L, !anyDuplicated(names(r$metrics)),
      all(vapply(r$metrics, is.numeric, logical(1))))
    if (!length(metrics)) metrics <- names(r$metrics)
    if (!setequal(metrics, names(r$metrics))) stop("Inconsistent metrics at job ", i)
    jobs$panel_hash[i] <- r$panel_hash
    d <- r$diagnostics
    if (!is.null(d) && nrow(d) > 0L) {
      jobs$diagnostic_rows[i] <- nrow(d)
      # grid_score_fit also supplies an internal case_id and method.
      clash <- names(d) %in% c(key, "panel_hash")
      names(d)[clash] <- paste0("fit_", names(d)[clash])
      diag_rows[[length(diag_rows) + 1L]] <- data.frame(
        jobs[rep(i, nrow(d)), c(key, "panel_hash")], d, row.names = NULL)
    }
  }
  if (length(intersect(metrics, c(key, "panel_hash", "status", "reference", "comparison"))))
    stop("A metric name conflicts with report identifiers.")
  diagnostics <- if (length(diag_rows)) do.call(rbind, diag_rows) else
    jobs[FALSE, c(key, "panel_hash")]

  # Align by panel identity, independent of the order in the job list.
  # A missing model in a selected panel counts against its denominator.
  panels <- unique(plan[setdiff(key, "model")])
  panels <- panels[order(match(panels$case_id, cases), panels$replicate), ]
  align <- function(model) {
    ix <- match(paste(panels$case_id, panels$replicate, model),
                paste(jobs$case_id, jobs$replicate, jobs$model))
    z <- data.frame(panels, model = model, status = as.character(jobs$status[ix]),
                    panel_hash = jobs$panel_hash[ix], row.names = NULL)
    z$status[is.na(ix)] <- "absent"
    for (metric in metrics) z[[metric]] <- vapply(ix, function(i) {
      if (is.na(i) || !done[i]) NA_real_ else results[[i]]$metrics[[metric]]
    }, numeric(1))
    z
  }
  arms <- setNames(lapply(models, align), models)
  by_fit <- do.call(rbind, arms)
  hashes <- unique(by_fit[by_fit$status == "complete", c("case_id", "replicate", "panel_hash")])
  if (anyDuplicated(hashes[c("case_id", "replicate")]))
    stop("Inconsistent panel hashes for the same case and replicate.")
  groups <- c("profile", "case_id", "model")
  coverage <- aggregate(by_fit["status"], by_fit[groups], function(s)
    c(planned = length(s), completed = sum(s == "complete"), pending = sum(s == "pending"),
      running = sum(s == "running"), failed = sum(s == "failed"), absent = sum(s == "absent")))
  coverage <- data.frame(coverage[groups], coverage$status)
  coverage$status <- ifelse(coverage$planned == coverage$completed, "complete", "incomplete")

  specs <- pilot_contrasts()
  pairs <- do.call(rbind, lapply(seq_len(nrow(specs)), function(j) {
    a <- arms[[specs$model[j]]]
    b <- arms[[specs$reference[j]]]
    matched <- a$status == "complete" & b$status == "complete"
    z <- data.frame(panels, model = specs$model[j], reference = specs$reference[j],
      comparison = specs$comparison[j], model_status = a$status, reference_status = b$status,
      status = ifelse(matched, "complete", "incomplete"),
      panel_hash = ifelse(matched, a$panel_hash, NA_character_), row.names = NULL)
    for (metric in metrics) z[[metric]] <- a[[metric]] - b[[metric]]
    z
  }))
  tables <- list(jobs = jobs, coverage = coverage, metrics_by_replicate = by_fit,
    diagnostics_by_replicate = diagnostics,
    model_summary = pilot_summarize(by_fit, groups, metrics), paired_by_replicate = pairs,
    paired_summary = pilot_summarize(pairs, c(groups, "reference", "comparison"), metrics))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  for (name in names(tables)) {
    path <- file.path(output, paste0(name, ".csv"))
    tmp <- tempfile(pattern = name, tmpdir = output)
    write.csv(tables[[name]], tmp, row.names = FALSE)
    if (!file.rename(tmp, path)) stop("Could not write ", path)
  }
  message("Verified ", sum(done), " of ", nrow(by_fit), " model fits for selected panels. ",
          "See coverage.csv for missing jobs and paired_summary.csv for metric denominators.")
  invisible(tables)
}
