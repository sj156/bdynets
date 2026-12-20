# The matched set is fixed before computing any model or paired summary.
# Only verified neutral results enter the analysis. Unreturned IDs stay visible.
map_report <- function(archive, jobs, out) {
  x <- read.csv(archive, stringsAsFactors = FALSE)
  x <- subset(x, method == "gls" & case == "01-graph-error")
  status <- data.frame(replicate = 1:50, status = "unreported", error = NA_character_,
    monitored = NA_integer_, failed_checks = NA_integer_, missing_checks = NA_integer_,
    max_rhat = NA_real_, min_ess = NA_real_, mixing_warning = NA)
  neutral <- vector("list", 50L)
  for (job in jobs) {
    if (is.null(job)) next
    i <- job$replicate
    stopifnot(is.numeric(i), length(i) == 1L, i %in% 1:50, status$status[i] == "unreported")
    state <- if (is.null(job$status)) "complete" else job$status
    stopifnot(state %in% c("pending", "running", "failed", "complete"))
    status$status[i] <- state
    if (state != "complete") {
      if (!is.null(job$error)) status$error[i] <- job$error
      next
    }
    z <- job$scores
    stopifnot(is.data.frame(z), nrow(z) > 0L, all(names(x) %in% names(z)),
      all(z$case == "01-graph-error" & z$method == "gls" &
          z$scenario == "neutral" & z$replicate == i))
    neutral[[i]] <- z[names(x)]
    d <- job$diagnostics
    status$mixing_warning[i] <- TRUE
    if (is.data.frame(d) && nrow(d)) {
      pass <- d$Converged
      if (is.null(pass)) pass <- d$PassRhat & d$PassESS
      stopifnot(length(pass) == nrow(d))
      status$monitored[i] <- nrow(d)
      status$failed_checks[i] <- sum(!pass, na.rm = TRUE)
      status$missing_checks[i] <- sum(is.na(pass))
      status$mixing_warning[i] <- anyNA(pass) || !all(pass)
      if (any(is.finite(d$SplitRhat))) status$max_rhat[i] <- max(d$SplitRhat, na.rm = TRUE)
      if (any(is.finite(d$ESS))) status$min_ess[i] <- min(d$ESS, na.rm = TRUE)
    }
  }
  ids <- which(status$status == "complete")
  n <- length(ids)
  if (n) x <- rbind(x, do.call(rbind, neutral[ids]))
  maps <- c(Correct = "T50-error0", Neutral = "neutral", Displaced = "T50-error25")
  extract <- function(map) {
    z <- x[x$scenario == maps[[map]] & x$replicate %in% ids, ]
    get_score <- function(window, metric, cells, allow_na = FALSE) {
      v <- z[z$window == window & z$metric == metric, ]
      if (anyDuplicated(v$replicate) || !setequal(v$replicate, ids) ||
          any(v$cells != cells) || (!allow_na && any(!is.finite(v$value))))
        stop("Missing, duplicated or invalid score for ", map, " / ", window, " / ", metric)
      v$value[match(ids, v$replicate)]
    }
    selected <- get_score("pairs-cross", "selected", 380)
    recall <- get_score("pairs-cross", "recall", 380)
    precision <- get_score("pairs-cross", "precision", 380, TRUE)
    tp <- 20 * recall
    stopifnot(all(selected %in% 0:380), all(recall >= 0 & recall <= 1),
      all(abs(tp - round(tp)) < 1e-8), all(tp <= selected + 1e-8),
      all(is.na(precision) == (selected == 0)),
      all(abs(precision[selected > 0] * selected[selected > 0] - tp[selected > 0]) < 1e-8))
    rate <- function(window) {
      if (map == "Correct") return(rep(NA_real_, n))
      r <- get_score(window, "selection_rate", 5)
      k <- get_score(window, "selected", 5)
      stopifnot(all(k %in% 0:5), all(abs(5 * r - k) < 1e-8))
      r
    }
    # The displaced map retains 15 true links. Partition each panel's 20
    # true links into mapped and omitted links, with the same partition
    # used to evaluate the neutral fit. Only aggregate figures are archived
    # for the correct-map screen.
    omitted <- rate("pairs-removed")
    retained <- (round(tp) - round(5 * omitted)) / 15
    stopifnot(all(is.na(retained) | (retained >= 0 & retained <= 1)))
    data.frame(replicate = ids, map = rep(map, n), selected = selected, true_positive = round(tp),
      F1 = 2 * tp / (20 + selected), precision = precision, recall = recall,
      retained = retained, removed = omitted, inserted = rate("pairs-inserted"),
      MAE = get_score("all", "mae", 400), NLPD = get_score("all", "mean_neg_log_prob", 400))
  }
  rows <- lapply(names(maps), extract)
  names(rows) <- names(maps)
  metrics <- c("F1", "precision", "recall", "retained", "removed", "inserted", "MAE", "NLPD")
  comparisons <- list(c("Correct", "Neutral"), c("Displaced", "Neutral"), c("Displaced", "Correct"))
  summarize <- function(pair) {
    a <- rows[[pair[1]]][metrics]
    paired <- length(pair) == 2L
    if (paired) a <- a - rows[[pair[2]]][metrics]
    do.call(rbind, lapply(metrics, function(m) {
      value <- a[[m]][!is.na(a[[m]])]
      k <- length(value)
      z <- data.frame(map = pair[1], metric = m, matched = n, scored = k, undefined = n - k,
        mean = if (k) mean(value) else NA_real_, se = if (k > 1) sd(value)/sqrt(k) else NA_real_)
      if (!paired) return(z)
      gain <- if (m %in% c("MAE", "NLPD", "inserted")) -value else value
      data.frame(z, reference = pair[2], wins = sum(gain > 1e-12),
        ties = sum(abs(gain) <= 1e-12), losses = sum(gain < -1e-12))
    }))
  }
  means <- do.call(rbind, lapply(names(maps), summarize))
  paired <- do.call(rbind, lapply(comparisons, summarize))
  tables <- list(summary = means, paired = paired, by_replicate = do.call(rbind, rows), status = status)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  for (name in names(tables))
    write.csv(tables[[name]], file.path(out, paste0("map-", gsub("_", "-", name), ".csv")), row.names = FALSE)

  fmt <- function(y) ifelse(is.na(y), "---", sprintf("$%.3f$", y))
  line <- function(x) paste0(paste(x, collapse = " & "), " \\\\")
  arm <- function(m) line(c(m, fmt(means$mean[means$map == m & means$metric != "NLPD"])))
  contrast <- function(p) {
    cell <- function(m) {
      v <- paired[paired$map == p[1] & paired$reference == p[2] & paired$metric == m, ]
      c(fmt(v$mean), fmt(v$se), paste(v$wins, v$ties, v$losses, sep = "/"))
    }
    line(c(paste0("\\multicolumn{2}{@{}l}{", p[1], " $-$ ", p[2], "}"), cell("F1"), cell("MAE")))
  }
  flags <- sum(status$mixing_warning, na.rm = TRUE)
  empty <- sum(is.na(tables$by_replicate$precision))
  tex <- c("\\begin{table}[tbp]", "\\centering\\small\\setlength{\\tabcolsep}{2.5pt}",
    paste0("\\caption{", if (n < 50L) "\\textbf{Partial results.} " else "",
        "GLS link recovery and one-step forecasts on ", n, " of 50 matched panels.}"),
    "\\label{tab:map-neutral}", "\\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}lrrrrrrr@{}}",
    "\\toprule", line(c("Map", "$F_1$", "Precision", "Recall", "Retained", "Omitted", "Inserted", "MAE")),
    "\\midrule", vapply(names(maps), arm, ""), "\\midrule",
    line(c("\\multicolumn{2}{@{}l}{Paired differences}", "\\multicolumn{3}{c}{$F_1$}",
           "\\multicolumn{3}{c}{MAE}")), "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
    line(c("\\multicolumn{2}{@{}l}{First minus second}", rep(c("Mean", "SE", "W/T/L"), 2))),
    vapply(comparisons, contrast, ""), "\\bottomrule", "\\end{tabular*}",
    "\\par\\smallskip\\begin{minipage}{\\linewidth}\\footnotesize",
    "Entries average panel scores. Neutral gives all cross-links equal prior affinity.",
    "Retained, omitted and inserted give selection rates for the 15 true links retained by the displaced",
    "map, its five omitted true links and their five false replacements. Both rows use the same groups.",
    "SE uses paired differences across panels. W/T/L counts wins, ties and losses for the first map",
    "using higher $F_1$ or lower MAE.",
    if (empty) paste0("Precision is undefined for ", empty, " empty selections."),
    "In the original analysis, 6 of 100 map-based fits had at least one $\\widehat R>1.01$.",
    paste0("Mixing checks failed or were unavailable for ", flags, " of ", n,
           " neutral fits. All completed fits were retained."),
    "\\end{minipage}", "\\end{table}")
  writeLines(tex, file.path(out, "map-comparison.tex"))
  message(n, "/50 matched panels, ", flags, " neutral fits with failed or missing checks. See map-status.csv.")
  if (n < 50L) message("Missing neutral replicates: ", paste(setdiff(1:50, ids), collapse = ", "))
  invisible(tables)
}
