draw_interchange_frame <- function(panel, index, heading, subtitle, source, label_positions) {
  previous <- par(mar = c(5.15, 4.5, 4.1, 2.0), family = "sans", fg = "#284052",
                  col.axis = "#44586a", col.lab = "#34495e", las = 1)
  on.exit(par(previous))
  n <- panel$network$nodes
  span <- max(diff(range(n$x)), 1)
  plot(panel, time_index = index, color_center = 0, node_labels = FALSE,
       axes = FALSE, ann = FALSE, frame.plot = FALSE,
       xlim = range(n$x) + c(-1, 1) * 0.09 * span)
  if (is.null(attr(panel$network, "schematic_layout")))
    points(n$x, n$y, pch = 21, bg = "white", col = "#173e60", lwd = 1.5, cex = .95)
  labels <- if (is.null(n$label)) n$node_id else n$label
  positions <- rep(3L, nrow(n))
  at <- match(names(label_positions), labels, nomatch = 0L)
  positions[at[at > 0L]] <- label_positions[at > 0L]
  text(n$x, n$y, labels, pos = positions, offset = .48, font = 2,
       cex = .84, col = "#20374a")
  mtext(heading, 3, line = 2.45, adj = 0, font = 2, cex = 1.16, col = "#193750")
  mtext(subtitle, 3, line = 1.15, adj = 0, cex = .79, col = "#415569")
  mtext(source, 1, line = 3.35, adj = 0, cex = .63, col = "#415569")
  invisible()
}

draw_interchange_series <- function(panel, edge_id, comparison_hours) {
  previous <- par(mar = c(5.15, 4.7, 4.0, 1.5), family = "sans",
                  fg = "#284052", col.axis = "#44586a", col.lab = "#34495e", las = 1)
  on.exit(par(previous))
  series <- bdynets::network_trend(panel, edge_id, draw = FALSE)
  hours <- as.integer(format(series$time, "%H", tz = "UTC"))
  values <- series$value
  plot(hours, values, type = "n", xlab = "End of hour (UTC)", ylab = "Net interchange (MW)",
       xaxt = "n", bty = "l", ylim = range(c(values, 0), na.rm = TRUE))
  ticks <- c(seq(0, 21, by = 3), 23)
  axis(1, at = ticks, labels = sprintf("%02d:00", ticks), cex.axis = .8)
  abline(h = 0, col = "#758696", lty = 2)
  abline(v = comparison_hours, col = "#bac9d4", lty = 3)
  lines(hours, values, lwd = 2.3, col = "#1c6685")
  points(hours, values, pch = 19, cex = .68, col = "#1c6685")
  points(comparison_hours, values[match(comparison_hours, hours)], pch = 21, cex = 1.4,
         bg = "#e4a24b", col = "#754a1a")
  mtext("Ontario–New York interchange over 24 hours", 3, line = 2.55, adj = 0,
        font = 2, cex = 1.16, col = "#193750")
  mtext("15 July 2025 UTC  |  Positive is IESO to NYIS; negative is NYIS to IESO",
        3, line = 1.28, adj = 0, cex = .79, col = "#415569")
  mtext("Source: U.S. EIA Form 930  |  Markers highlight the two network frames.",
        1, line = 3.65, adj = 0, cex = .63, col = "#415569")
  invisible()
}

write_figure <- function(path, draw, ...) {
  bdynets::traffic_map_output(function() draw(...), output_file = path,
                             width = 10, height = 6.9, dpi = 170, draw = FALSE)
}
