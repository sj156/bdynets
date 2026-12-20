# Each independent replicate supplies both methods and all four conditions.
# No fitting, data generation or incomplete-panel estimates in this report.
study3_tables <- function(scores, out) {
  cols <- c("scenario", "replicate", "method", "window", "metric", "cells", "value")
  if (!is.data.frame(scores) || anyDuplicated(names(scores)) || !all(cols %in% names(scores)))
    stop("Expected a long score table with columns ", paste(cols, collapse = ", "))
  if (!dir.exists(out)) stop("Missing report directory: ", out)
  s <- scores[cols]
  levels <- c("off", "on")
  windows <- c("first", "early", "quiet")
  scenario <- function(local, transmit) paste0("local-", local, "-transmit-", transmit)
  cases <- c(scenario(levels, "off"), scenario(levels, "on"))
  ids <- as.character(s$replicate)
  if (nrow(s) != 1200L || anyNA(s) || !all(s$metric == "mae") ||
      !all(s$scenario %in% cases) || !all(s$method %in% c("gls", "gls-own")) ||
      !all(s$window %in% windows) || !all(grepl("^[0-9]+$", ids)) ||
      !all(as.integer(ids) %in% 1:50) ||
      !is.numeric(s$value) || any(!is.finite(s$value) | s$value < 0) ||
      !is.numeric(s$cells) || any(!is.finite(s$cells) | s$cells <= 0 | s$cells != floor(s$cells)))
    stop("Expected 50 replicates, four conditions, two GLS methods and three MAE windows with positive cell counts.")
  s$replicate <- as.integer(ids)
  key <- paste(s$scenario, s$window, s$method, s$replicate)
  if (anyDuplicated(key)) stop("Duplicate scenario, window, method and replicate.")
  z <- expand.grid(replicate = 1:50, local = levels, window = windows,
                   KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  # Match by ID before subtracting. The test masks may vary across panels
  # and local conditions, but must agree across each four-score comparison.
  for (tx in levels) {
    for (method in c("gls-own", "gls")) {
      index <- match(paste(scenario(z$local, tx), z$window, method, z$replicate), key)
      if (anyNA(index)) stop("Incomplete score pairing.")
      if (is.null(z$cells)) z$cells <- s$cells[index]
      if (any(z$cells != s$cells[index])) stop("Unmatched target-time cell counts.")
      prefix <- if (method == "gls-own") "own_" else "network_"
      z[[paste0(prefix, tx)]] <- s$value[index]
    }
    z[[paste0("gain_", tx)]] <- z[[paste0("own_", tx)]] - z[[paste0("network_", tx)]]
  }
  z$adjusted_gain <- z$gain_on - z$gain_off
  se <- function(x) sd(x) / sqrt(length(x))
  panels <- split(z, rep(1:6, each = 50L))
  raw <- do.call(rbind, lapply(panels, function(p) {
    do.call(rbind, lapply(levels, function(tx) {
      gain <- p[[paste0("gain_", tx)]]
      data.frame(scenario = scenario(p$local[1], tx), local = p$local[1], transmission = tx,
        window = p$window[1], n = nrow(p), cells = sum(p$cells),
        own = mean(p[[paste0("own_", tx)]]), network = mean(p[[paste0("network_", tx)]]),
        gain = mean(gain), se = se(gain))
    }))
  }))
  adjusted <- do.call(rbind, lapply(panels, function(p)
    data.frame(local = p$local[1], window = p$window[1], n = nrow(p), cells = sum(p$cells),
      gain_off = mean(p$gain_off), gain_on = mean(p$gain_on),
      adjusted_gain = mean(p$adjusted_gain), se = se(p$adjusted_gain))))
  stopifnot(all(is.finite(unlist(raw[c("own", "network", "gain", "se")]))),
            all(is.finite(adjusted$adjusted_gain)), all(is.finite(adjusted$se)))

  number <- function(x) sprintf("%.2f", ifelse(abs(x) < .005, 0, x))
  estimate <- function(x, error) paste0("$", number(x), "$ (", number(error), ")")
  line <- function(x) paste0(paste(x, collapse = " & "), " \\\\")
  body <- vapply(seq_len(nrow(adjusted)), function(i) {
    a <- adjusted[i, ]
    by_tx <- function(tx) {
      r <- raw[raw$scenario == scenario(a$local, tx) & raw$window == a$window, ]
      c(number(r$own), number(r$network), estimate(r$gain, r$se))
    }
    window <- if (a$local == "off") switch(a$window, first = "First", early = "Early", quiet = "Quiet") else ""
    paste0(if (i %in% c(3, 5)) "\\addlinespace[3pt]\n" else "",
      line(c(window, if (a$local == "off") "Off" else "On", by_tx("off"), by_tx("on"),
             estimate(a$adjusted_gain, a$se))))
  }, character(1))
  tex <- c("\\begin{table}[tbp]", "\\centering\\footnotesize\\setlength{\\tabcolsep}{1.5pt}",
    "\\caption{One-step forecasts of downstream counts with and without upstream transmission.}",
    "\\label{tab:study3-gains}", "\\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}llrrrrrrr@{}}",
    "\\toprule", line(c("", "Local", "\\multicolumn{3}{c}{Transmission off}",
                       "\\multicolumn{3}{c}{Transmission on}", "Adjusted")),
    "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
    line(c("Window", "surges", rep(c("Own", "Network", "Gain (SE)"), 2), "gain (SE)")),
    "\\midrule", body, "\\bottomrule", "\\end{tabular*}",
    "\\par\\smallskip\\begin{minipage}{\\linewidth}\\footnotesize",
    "Own and Network give mean absolute errors for own-history and network adaptive GLS.",
    "Gain is Own minus Network. Adjusted gain subtracts the transmission-off gain from the",
    "transmission-on gain for each replicate. Means and paired standard errors (SE) use",
    "50 equally weighted independent replicates. First and Early cover offsets 1 and 1--3",
    "after upstream onset. Quiet excludes offsets 0--12 and local surge periods.",
    "\\end{minipage}", "\\end{table}")
  write.csv(z, file.path(out, "study3-by-replicate.csv"), row.names = FALSE)
  write.csv(raw, file.path(out, "study3-summary.csv"), row.names = FALSE)
  write.csv(adjusted, file.path(out, "study3-adjusted.csv"), row.names = FALSE)
  writeLines(tex, file.path(out, "study3-table.tex"))
  invisible(list(by_replicate = z, summary = raw, adjusted = adjusted))
}
