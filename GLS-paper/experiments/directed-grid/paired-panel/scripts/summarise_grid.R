# Combine a paired panel with four core methods per condition.
condition_labels <- c(physical_static="Physical, static, q=0.10",
  physical_dynamic="Physical, dynamic, q=0.10", mixed_static="Mixed, static, q=0.10",
  mixed_dynamic="Mixed, dynamic, q=0.10", physical_static_q015="Physical, static, q=0.15",
  physical_dynamic_q015="Physical, dynamic, q=0.15", mixed_static_q015="Mixed, static, q=0.15",
  mixed_dynamic_q015="Mixed, dynamic, q=0.15")
archived_condition_labels <- c(null="No network effect",
  strong_mixed_dynamic="Mixed, dynamic, strong signal")
method_labels <- c(dynamic_physical = "Dynamic physical GLS", dynamic_constant = "Dynamic constant GLS",
                   static_physical = "Static physical GLS", lasso = "Poisson lasso")
method_colours <- c(dynamic_physical = "#176484", dynamic_constant = "#A34F13",
                    static_physical = "#28745C", lasso = "#71578C")
method_lines <- c(dynamic_physical = 1, dynamic_constant = 2, static_physical = 3, lasso = 4)

required_columns <- list(
  scores = c("summary", "count_MAE", "count_RMSE", "coverage95", "width95", "mean_neg_log_prob", "retained_pairs"),
  recovery = c("summary", "group", "pairs", "active_pairs", "selected_pairs", "TP", "FP",
               "FN", "precision", "recall", "F1", "trajectory_RMSE", "amplitude_bias",
               "amplitude_ratio", "trajectory_correlation", "correlation_pairs"),
  path = c("candidate","size","penalty","validation_loss","primary",
           "sensitivity","continuous"),
  chain_jaccard = c("rule","chain1","chain2","jaccard"),
  chains = c("chain","retained","network_RMS","tau","selected_pairs"),
  diagnostics = c("ParameterType","Parameter","SplitRhat","ESS","Converged")
)

read_grid_tables <- function(run) {
  index <- expand.grid(case_id = names(condition_labels), method = names(method_labels),
                       stringsAsFactors = FALSE)
  tables <- list()
  missing <- character()
  for (name in names(required_columns)) {
    jobs <- if (name %in% c("chain_jaccard", "chains", "diagnostics"))
      index[index$method != "lasso", ] else index
    path <- file.path(run, "fits", jobs$case_id, jobs$method, paste0(name, ".csv"))
    missing <- c(missing, path[!file.exists(path)])
    if (!all(file.exists(path))) next
    records <- lapply(seq_along(path), function(i) {
      d <- read.csv(path[i], stringsAsFactors = FALSE, check.names = FALSE)
      columns <- c("case_id", "method", required_columns[[name]])
      if (!all(columns %in% names(d))) {
        stop("Missing columns in ", path[i], ": ", paste(setdiff(columns, names(d)), collapse = ", "))
      }
      if (!nrow(d) || any(d$case_id != jobs$case_id[i] | d$method != jobs$method[i])) {
        stop("Unexpected case/method in ", path[i])
      }
      if (name == "scores") {
        expected <- if (jobs$method[i] == "lasso") "validation_min" else
          c("continuous", "paired_1se", "tolerance_007")
        stopifnot(!anyDuplicated(d$summary), setequal(d$summary, expected),
                  all(is.finite(d$count_RMSE)), all(is.finite(d$count_MAE)))
      }
      d
    })
    columns <- Reduce(union, lapply(records, names))
    tables[[name]] <- do.call(rbind, lapply(records, function(d) {
      d[setdiff(columns, names(d))] <- NA
      d[columns]
    }))
  }
  if (length(missing)) stop(length(missing), " required tables pending; first missing file: ", missing[1])
  stopifnot(!anyDuplicated(tables$recovery[c("case_id","method","summary","group")]),
            all(tables$path$size >= 0 & tables$path$size <= 576),
            all(is.finite(tables$path$validation_loss)))
  tables
}

is_primary <- function(d) d$summary == ifelse(d$method == "lasso", "validation_min", "paired_1se")

grid_plot_paths <- function(d, metric = "test_deviance") {
  # Inverse-hyperbolic-sine spacing makes sparse supports distinguishable;
  # tick labels give exact untransformed pair counts and include the dense GLS fit.
  ticks <- c(0, 10, 25, 50, 100, 250, 576)
  scale_size <- function(size) asinh(size / 20)
  labels <- c(condition_labels,archived_condition_labels)
  cases <- intersect(names(labels),unique(d$case_id))
  n_rows <- ceiling(length(cases)/3L)
  panels <- c(seq_along(cases),rep(0L,n_rows*3L-length(cases)))
  layout(rbind(matrix(panels,ncol=3,byrow=TRUE),rep(length(cases)+1L,3)),
         heights=c(rep(1,n_rows),.28))
  par(oma = c(2.7, 3.1, .7, .4), mar = c(2.2, 2.5, 2.1, .8),
      mgp = c(2.4, .55, 0), tcl = -.23, las = 1, bty = "l",
      cex.axis = .82, col.axis = "#333333", col.lab = "#333333")
  for (case in cases) {
    panel <- d[d$case_id == case, ]
    plot(NA, xlim = range(scale_size(ticks)), ylim = extendrange(panel[[metric]], f = .08),
         xaxt = "n", xlab = "", ylab = "", main = labels[[case]], cex.main = 1.03)
    axis(1, scale_size(ticks), labels = ticks)
    abline(h = axTicks(2), col = "#E3E5E6", lwd = .7)
    for (method in names(method_labels)) {
      s <- panel[panel$method == method, ]
      path <- s[!s$continuous, ]
      path <- path[order(path$size, -path$penalty, na.last = TRUE), ]
      col <- method_colours[[method]]
      lines(scale_size(path$size), path[[metric]], col = col,
            lty = method_lines[[method]], lwd = 1.5)
      points(scale_size(path$size), path[[metric]], col = col, pch = ".", cex = .9)
      for (marker in c("continuous","primary")) {
        on <- which(s[[marker]])
        points(scale_size(s$size[on]), s[[metric]][on],
               pch = if (marker == "primary") 21 else 24,
               bg = if (marker == "primary") col else "white", col = col, lwd = 1.2, cex = .95)
      }
    }
  }
  par(mar = rep(0, 4))
  plot.new()
  legend(.5, .77, xjust = .5, yjust = .5, xpd = NA, legend = unname(method_labels),
         col = unname(method_colours), lty = unname(method_lines), lwd = 1.5,
         ncol = 4, bty = "n", cex = .88)
  legend(.5, .23, xjust = .5, yjust = .5, xpd = NA,
         legend = c("Validation-selected support", "Continuous GLS"),
         pch = c(21,24), pt.bg = c("#404040","white"), col = "#404040", ncol = 2,
         bty = "n", cex = .84)
  mtext("Retained directed lag pairs (asinh spacing)", side = 1, outer = TRUE, line = 1.1, cex = .92)
  mtext(if (metric == "validation_loss") gsub("_", " ", d$criterion[1L]) else "Test Poisson deviance per observation", side = 2, outer = TRUE, las = 0, line = 1.65, cex = .92)
}

grid_plot_recovery <- function(d) {
  cases <- c("physical_dynamic", "mixed_dynamic")
  data <- d[is_primary(d) & d$group == "active" & d$case_id %in% cases, ]
  stopifnot(nrow(data) == 8L)
  limits <- c(0, max(c(1.15, data$amplitude_ratio[is.finite(data$amplitude_ratio)] * 1.08)))
  layout(matrix(1:4, 2, byrow = TRUE))
  par(oma = c(2.55, .3, .6, .6), mgp = c(1.9,.5,0), tcl = -.2, las = 1, bty = "l",
      cex.axis = .85, col.axis = "#333333", col.lab = "#333333")
  for (case in cases) {
    s <- data[data$case_id == case, ]
    s <- s[match(names(method_labels), s$method), ]
    pos <- rev(seq_along(method_labels))
    for (amp in c(TRUE, FALSE)) {
      par(mar = c(2.85, if (amp) 9.7 else 1.6, 2.2, if (amp) .8 else 4.2))
      value <- if (amp) s$amplitude_ratio else s$trajectory_correlation
      plot(NA, xlim = if (amp) limits else c(-1,1), ylim = c(.45,4.55), yaxt = "n", ylab = "",
           xlab = if (amp) "Median estimated / true RMS amplitude" else "Median trajectory correlation",
           main = if (amp) condition_labels[[case]] else "", cex.main = 1)
      if (amp) axis(2, pos, labels = unname(method_labels), lwd = 0, lwd.ticks = 0)
      abline(h = pos, col = "#E3E5E6", lwd = .7)
      abline(v = if (amp) 1 else 0, lty = 2, col = "#888888")
      points(value, pos, pch = 19, cex = 1.2, col = method_colours[s$method])
      if (!amp) {
        missing <- !is.finite(value)
        text(rep(0, sum(missing)), pos[missing], "undefined", cex = .75, col = "#545454")
        mtext(sprintf("%d/%d", s$correlation_pairs, s$active_pairs), side = 4, at = pos,
              line = .35, las = 1, cex = .75, adj = 0)
      }
    }
  }
  mtext("Training window, 44 true pairs. Counts at right show pairs with defined correlations.",
        side = 1, outer = TRUE, line = .85, cex = .83)
}

save_grid_plot <- function(out, name, width, height, draw, data) {
  pdf(file.path(out, paste0(name, ".pdf")), width = width, height = height,
      useDingbats = FALSE, family = "Helvetica")
  tryCatch(draw(data), finally = dev.off())
  png(file.path(out, paste0(name, ".png")), width = width, height = height,
      units = "in", res = 180, type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
  tryCatch(draw(data), finally = dev.off())
}

grid_primary_comparison <- function(tables) {
  primary <- tables$scores[is_primary(tables$scores), ]
  all_pairs <- tables$recovery[is_primary(tables$recovery) & tables$recovery$group == "all",
    c("case_id","method","summary","active_pairs","TP","FP","FN","precision","recall","F1")]
  result <- merge(primary, all_pairs, by = c("case_id","method","summary"))
  stopifnot(nrow(result) == length(unique(primary$case_id))*length(method_labels),
            !anyDuplicated(result[c("case_id", "method")]))
  result
}

summarise_grid <- function(run) {
  tables <- read_grid_tables(run)
  tables$primary_comparison <- grid_primary_comparison(tables)
  out <- file.path(run, "evaluation")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  for (name in names(tables))
    write.csv(tables[[name]], file.path(out, paste0(name, ".csv")), row.names = FALSE)
  for (d in split(tables$path, tables$path$criterion))
    save_grid_plot(out, paste0("validation_", d$criterion[1L], "_by_support"), 11.5,
    if(length(unique(tables$path$case_id))>6L) 9.5 else 7.1,
    function(d) grid_plot_paths(d, "validation_loss"), d)
  save_grid_plot(out, "active_trajectory_recovery", 10.1, 5.5, grid_plot_recovery, tables$recovery)
  message("Summarised ",nrow(tables$primary_comparison)," fits in ",normalizePath(out))
  invisible(tables)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (length(args) != 1L) stop("Rscript summarise_grid.R <run-directory>")
  summarise_grid(args[1L])
}
