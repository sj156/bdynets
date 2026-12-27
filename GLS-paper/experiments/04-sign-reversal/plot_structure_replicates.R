# Rscript plot_structure_replicates.R ROOT FIRST LAST OUTPUT.csv|OUTPUT.pdf
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(dirname(normalizePath(gsub("~+~", " ", script, fixed=TRUE))), "driver-options.R"))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L || any(!grepl("^[0-9]+$", args[2:3])))
  stop("Usage: Rscript plot_structure_replicates.R ROOT FIRST LAST OUTPUT.csv|OUTPUT.pdf")
output_type <- match.arg(tolower(tools::file_ext(args[4])), c("csv", "pdf"))
root <- normalizePath(args[1], mustWork = TRUE)
first <- as.integer(args[2])
last <- as.integer(args[3])
stopifnot(first >= 1L, last >= first, last <= 100L)
strengths <- c(.15, .20, .25, .30)
dss <- bdynets:::.gls_launcher_selection()=="dss"
methods <- if (dss) c("Full GLS", "GLSS", "PDP") else c("GLS screen", "PDP")
n_active <- 58L
n_inactive <- 812L

read_fit <- function(id, strength) {
  case <- s4_case(s4_rep(root,id),sprintf("rho-%03d",round(100*strength)))
  directory <- s4_methods(case)
  gls_dir <- s4_gls_dir(case,Sys.getenv("BDYNETS_REVERSAL_METHODS","methods"))
  pairs <- read.csv(file.path(gls_dir, "pairs.csv"))
  scores <- read.csv(file.path(gls_dir, "scores.csv"))
  decisions <- c("continuous", if (dss) "paired_1se")
  gls <- lapply(seq_along(decisions), function(m) {
    edges <- pairs[pairs$decision == decisions[m] & pairs$source != pairs$target, ]
    active <- edges$true_pre != 0
    target <- edges$true_pre[active]
    both <- edges$selected[active] & edges$estimated_pre[active] * target > 0 &
      edges$estimated_post[active] * target < 0
    excluded <- sum(!active & !edges$selected)
    score <- scores[scores$decision == decisions[m], ]
    stopifnot(nrow(edges) == n_active + n_inactive, !anyDuplicated(edges[c("source","target")]),
              sum(active) == n_active, all(abs(target) == strength),
              all(edges$true_post == -edges$true_pre), nrow(score) == 1L,
              sum(both) == score$cross_both_signs,
              sum(edges$selected[active]) == score$cross_TP,
              n_inactive - excluded == score$cross_FP)
    data.frame(method = methods[m], both = sum(both), excluded = excluded)
  })
  metrics <- do.call(rbind, gls)
  if (output_type == "pdf") {
    # Only the comparison plot uses the native PDP training fit.
    pdp <- read.csv(file.path(directory, "pdp", "training-structure.csv"))
    pdp <- pdp[pdp$group == "cross" & pdp$method == "native", ]
    both <- pdp$joint_sign_recovery * n_active
    stopifnot(nrow(pdp) == 1L, pdp$train_length == 300L, pdp$TP + pdp$FN == n_active,
              abs(both - round(both)) < 1e-7, both >= 0, round(both) <= pdp$TP,
              pdp$FP >= 0, pdp$FP <= n_inactive)
    metrics <- rbind(metrics, data.frame(method = "PDP", both = round(both),
                                         excluded = n_inactive - pdp$FP))
  }
  data.frame(replicate = id, strength, method = metrics$method,
             recovery = 100 * metrics$both / n_active,
             specificity = 100 * metrics$excluded / n_inactive)
}
panels <- expand.grid(replicate = seq.int(first, last), strength = strengths)
panel_data <- do.call(rbind, Map(read_fit, panels$replicate, panels$strength))

# Layout in PDF points at the paper's actual text width.
width <- 431
height <- 268
ink <- "#1E2D39"
muted <- "#53636C"
guide <- "#E0E5E7"
axis_col <- "#B9C3C8"
method_col <- c("#396F99", "#BD5734", "#32766B")
method_shape <- c(22, 21, 24)

label <- function(x, y, value, size = 8, align = .5, col = ink, font = 1, rot = 0) {
  text(x, y, value, cex = size / 9, adj = c(align, .5), col = col, font = font, srt = rot)
}
heading <- function(letter, title, y) {
  label(2, y, letter, 10.1, 0, font = 2)
  label(16, y, title, 10.1, 0, font = 2)
}
pooled_panel <- function() {
  heading("A", sprintf("Mean recovery across %d replicates", nrow(panels)), 257)
  metrics <- c("recovery", "specificity")
  origin <- c(69, 266)
  span <- 128
  rows <- c(215, 196, 177)
  for (m in seq_along(methods)) {
    points(6, rows[m], pch = method_shape[m], col = method_col[m], bg = method_col[m], cex = .93)
    label(15, rows[m], methods[m], size = 8.3, align = 0)
  }
  for (k in seq_along(metrics)) {
    start <- origin[k]
    label(start, 237, c("Both signs recovered", "Inactive edges excluded")[k], 8.7, 0, font = 2)
    axis <- start + span * c(0, .5, 1)
    segments(axis, min(rows) - 6, axis, max(rows) + 6, col = guide, lwd = .6)
    label(axis, min(rows) - 13, c("0", "50", "100"), 7.2, col = muted)
    for (m in seq_along(methods)) {
      pct <- mean(panel_data[[metrics[k]]][panel_data$method == methods[m]])
      end <- start + span * pct / 100
      if (pct > 0) rect(start, rows[m] - 2.7, end, rows[m] + 2.7,
                        border = NA, col = method_col[m])
      if (pct == 0) segments(start, rows[m] - 2.7, start, rows[m] + 2.7, col = method_col[m], lwd = 1)
      label(end + 3.5, rows[m], sprintf("%.1f%%", pct), 7.6, 0, col = ink)
    }
  }
}

strength_panel <- function(x, y, side, i) {
  # Both axes span 0 to 100%. Never move observations off their measured values.
  inset <- 2.8
  span <- side - 2 * inset
  pos <- inset + span * c(0, .5, 1)
  segments(x + side / 2, y, x + side / 2, y + side, col = guide, lwd = .55, lty = "22")
  segments(x, y + side / 2, x + side, y + side / 2, col = guide, lwd = .55, lty = "22")
  rect(x, y, x + side, y + side, border = axis_col, lwd = .7)
  label(x + pos, y - 8.5, c("0", "50", "100"), 7, col = muted)
  if (i == 1L) label(x - 5, y + pos, c("0","50","100"), 7, 1, muted)
  label(x + side / 2, y + side + 10, sprintf("\u03c1 = %.2f", strengths[i]), 8.5, font = 2)
  for (m in seq_along(methods)) {
    fit <- panel_data[panel_data$method == methods[m] & panel_data$strength == strengths[i], ]
    px <- x + inset + span * fit$specificity / 100
    py <- y + inset + span * fit$recovery / 100
    points(px, py, pch = method_shape[m], cex = .69, lwd = .7,
           col = adjustcolor(method_col[m], alpha.f = .68), bg = NA)
    points(mean(px), mean(py), pch = method_shape[m], cex = 1.06, lwd = .8,
           col = method_col[m], bg = method_col[m])
  }
}
draw <- function(path) {
  cairo_pdf(path, width = width / 72, height = height / 72, family = "sans", pointsize = 9)
  on.exit(dev.off())
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", lend = "butt", family = "sans")
  plot.new()
  plot.window(c(0, width), c(0, height))
  pooled_panel()
  heading("B", "Joint recovery by signal strength", 140)
  points(c(319, 379), rep(140, 2), pch = 21, col = muted, bg = c(NA, muted), cex = c(.74, 1.04))
  label(c(325, 386), rep(140, 2), c("Replicate", "Mean"), 7.7, 0, muted)
  label(5.5, 74, "Both signs recovered (%)", 7.8, rot = 90)
  for (i in seq_along(strengths)) strength_panel(33 + 99*(i-1L), 35, 79, i)
  label(222, 8, "Inactive edges excluded (%)", 8.6)
}
if (output_type == "csv") {
  # In the pooled column each replicate contributes once, including to its SD.
  records <- rbind(transform(panel_data, strength = sprintf("%.2f", strength)),
                   transform(panel_data, strength = "Overall"))
  groups <- split(records, list(records$method, records$strength), drop = TRUE)
  table_rows <- lapply(groups, function(z) {
    data.frame(method = z$method[1], strength = z$strength[1], n = nrow(z),
               recovery_mean = mean(z$recovery), recovery_sd = sd(z$recovery),
               exclusion_mean = mean(z$specificity), exclusion_sd = sd(z$specificity))
  })
  write.csv(do.call(rbind, table_rows), args[4], row.names = FALSE)
} else {
  draw(args[4])
}
