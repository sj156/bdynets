#!/usr/bin/env Rscript
# Run after the study collector. Both roots may be the case directory or its parent.
# Rscript summarize.R RESULTS [SHARED_DATA]
case_directory <- function(path) {
  path <- normalizePath(path, mustWork = TRUE)
  if (basename(path) %in% c("03-surges","study3-upstream-surges")) path else file.path(path, "03-surges")
}

event_windows <- c("first", "early", "late", "quiet", "local", "local_only",
                   "source_only_first", "source_only_early", "source_only_late", "target")

read_event_counts <- function(root, manifest) {
  do.call(rbind, lapply(seq_len(nrow(manifest)), function(i) {
    row <- manifest[i, ]
    path <- file.path(root, row$path)
    if (!identical(unname(tools::md5sum(path)), row$panel_md5))
      stop("Panel checksum mismatch: ", path)
    panel <- readRDS(path)
    do.call(rbind, lapply(event_windows, function(window) {
      mask <- panel$windows[[window]][panel$split$test, , drop = FALSE]
      data.frame(scenario = row$scenario, replicate = row$replicate, window = window,
                 target_series = sum(colSums(mask) > 0), target_time_cells = sum(mask))
    }))
  }))
}

paired_improvement <- function(timing, manifest) {
  # A positive gain means that including upstream history reduced count MAE.
  # Use a common own-history comparator for both versions of full GLS.
  first <- subset(timing, window == "first")
  comparisons <- list()
  for (local in c("off", "on")) {
    conditions <- paste0("local-", local, "-transmit-", c("off", "on"))
    panels <- manifest[manifest$scenario %in% conditions, ]
    ids <- sort(unique(panels$replicate))
    if (!length(ids)) next
    off_panel <- panels[panels$scenario == conditions[1L], ]
    on_panel <- panels[panels$scenario == conditions[2L], ]
    seeds <- merge(off_panel, on_panel, by = "replicate")
    if (any(seeds$seed.x != seeds$seed.y)) stop("Transmission conditions use different seeds")
    score <- function(method_name, condition) {
      rows <- first[first$method == method_name & first$scenario == condition, ]
      rows$mae[match(ids, rows$replicate)]
    }
    for (method in intersect(c("gls", "gls-dss"), first$method)) {
      gain_off <- score("gls-own", conditions[1L]) - score(method, conditions[1L])
      gain_on <- score("gls-own", conditions[2L]) - score(method, conditions[2L])
      complete <- is.finite(gain_off) & is.finite(gain_on)
      difference <- (gain_on - gain_off)[complete]
      n <- length(difference)
      comparisons[[length(comparisons) + 1L]] <- data.frame(
        local = local, method = method, reference = "gls-own", window = "first",
        generated_ids = length(ids), paired_n = n,
        gain_off = if (n) mean(gain_off[complete]) else NA_real_,
        gain_on = if (n) mean(gain_on[complete]) else NA_real_,
        on_minus_off = if (n) mean(difference) else NA_real_,
        mcse = if (n > 1L) sd(difference) / sqrt(n) else NA_real_)
    }
  }
  do.call(rbind, comparisons)
}

diagnostic_flags <- function(root, jobs) {
  do.call(rbind, lapply(seq_len(nrow(jobs)), function(i) {
    job <- jobs[i, c("scenario", "replicate", "method", "status")]
    path <- file.path(root, job$scenario, sprintf(if (basename(root) == "study3-upstream-surges") "rep-%03d" else "rep-%05d", job$replicate),
                      job$method, "diagnostics.csv")
    values <- data.frame(available = FALSE, parameters = NA_integer_, flagged = NA_integer_,
                         unavailable = NA_integer_, max_rhat = NA_real_, min_ess = NA_real_,
                         network_rhat = NA_real_, network_ess = NA_real_, network_pass = NA)
    if (job$status == "complete" && file.exists(path)) {
      d <- read.csv(path, stringsAsFactors = FALSE)
      d <- d[d$ParameterType != "tau_fixed", , drop = FALSE]
      have_rhat <- is.finite(d$SplitRhat)
      have_ess <- is.finite(d$ESS)
      known <- have_rhat & have_ess & !is.na(d$PassRhat) & !is.na(d$PassESS)
      values$available <- TRUE
      values$parameters <- nrow(d)
      values$flagged <- sum(known & !(d$PassRhat & d$PassESS))
      values$unavailable <- sum(!known)
      if (any(have_rhat)) values$max_rhat <- max(d$SplitRhat[have_rhat])
      if (any(have_ess)) values$min_ess <- min(d$ESS[have_ess])
      network <- which(d$ParameterType == "network_RMS")
      if (length(network) == 1L) {
        values$network_rhat <- d$SplitRhat[network]
        values$network_ess <- d$ESS[network]
        if (known[network]) values$network_pass <- d$PassRhat[network] & d$PassESS[network]
      }
    }
    cbind(job, values)
  }))
}

directional_selection <- function(scores) {
  support <- subset(scores, metric == "selected" &
                      window %in% c("pairs-cross", "pairs-planted", "pairs-reverse", "pairs-unaffected"),
                    select = c(scenario, replicate, method, window, value, cells))
  names(support)[4:6] <- c("pair_group", "selected", "eligible")
  support$pair_group <- sub("^pairs-", "", support$pair_group)
  # Other cross-links exclude the designated forward pairs. They include the
  # reverse directions and any cross-links ending at unaffected targets.
  group_key <- c("scenario", "replicate", "method")
  totals <- subset(support, pair_group == "cross")
  planted <- subset(support, pair_group == "planted")
  grouped <- merge(totals, planted, by = group_key, all = TRUE,
                   suffixes = c("_cross", "_planted"))
  if (anyNA(grouped$eligible_cross) || anyNA(grouped$eligible_planted))
    stop("Missing cross or designated-forward counts for a scored method")
  other <- grouped[group_key]
  other$pair_group <- rep("other-cross", nrow(grouped))
  other$selected <- grouped$selected_cross - grouped$selected_planted
  other$eligible <- grouped$eligible_cross - grouped$eligible_planted
  if (any(other$selected < 0 | other$selected > other$eligible))
    stop("Designated-forward counts are inconsistent with total cross-link counts")
  support <- rbind(subset(support, pair_group != "cross"), other)
  # The eight designated forward pairs are genuinely active only when transmission is on.
  support$true_active <- ifelse(support$pair_group == "planted" &
                                  endsWith(support$scenario, "transmit-on"), support$eligible, 0L)
  support
}

summarize_surges <- function(results, data = results) {
  root <- case_directory(results)
  data_root <- case_directory(data)
  tables <- if (basename(root) == "study3-upstream-surges") file.path(root,"reports") else root
  scores <- read.csv(file.path(tables, "comparison.csv"), stringsAsFactors = FALSE)
  jobs <- read.csv(file.path(tables, "jobs.csv"), stringsAsFactors = FALSE)
  manifest <- read.csv(file.path(data_root, "panels.csv"), stringsAsFactors = FALSE)
  if (!nrow(manifest) || anyDuplicated(manifest[c("scenario", "replicate")]))
    stop("Expected one row per generated condition and replicate")
  key <- c("scenario", "replicate", "window")
  if (anyDuplicated(scores[c(key, "method", "metric")])) stop("Duplicated method scores")
  events <- read_event_counts(data_root, manifest)
  timing <- subset(scores, metric == "mae" & window %in% event_windows,
                   select = c(scenario, replicate, method, window, value, cells))
  names(timing)[names(timing) == "value"] <- "mae"
  timing <- merge(timing, events, by = key, all.x = TRUE)
  if (anyNA(timing$target_time_cells) || any(timing$cells != timing$target_time_cells))
    stop("Scored target-time cells differ from the frozen test event masks")
  timing$cells <- NULL
  timing <- timing[order(timing$scenario, timing$replicate, timing$method,
                         match(timing$window, event_windows)), ]
  primary <- paired_improvement(timing, manifest)
  support <- directional_selection(scores)
  simulated_jobs <- merge(manifest[c("scenario", "replicate")], jobs,
                          by = c("scenario", "replicate"))
  diag <- diagnostic_flags(root, subset(simulated_jobs, method %in% c("gls", "gls-own")))
  out <- file.path(tables, "primary")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  tables <- list("timing-mae" = timing, "paired-improvement" = primary,
                 "directional-selection" = support, "diagnostics" = diag)
  for (name in names(tables))
    write.csv(tables[[name]], file.path(out, paste0(name, ".csv")), row.names = FALSE)
  invisible(tables)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (!length(args) || length(args) > 2L)
    stop("Usage: Rscript summarize.R RESULTS [SHARED_DATA]", call. = FALSE)
  do.call(summarize_surges, as.list(args))
}
