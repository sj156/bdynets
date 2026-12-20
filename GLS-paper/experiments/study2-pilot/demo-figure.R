# Render the first active link of each kind, in input order. The common
# coefficient scale and training window are fixed across the three panels.
demo_figure <- function(paths, file) {
  types <- c("persistent", "dynamic", "both")
  ids <- as.character(paths$pair[match(types, paths$type)])
  stopifnot(!anyNA(ids), !anyDuplicated(ids))
  fields <- c("truth", "M6", "M2")
  rows <- lapply(ids, function(id) {
    z <- paths[paths$pair == id, ]
    z <- z[order(z$time), ]
    stopifnot(all(is.finite(as.matrix(z[fields]))), nrow(z) == 720L, all(z$time == 1:720))
    z
  })
  yy <- range(0, unlist(lapply(rows, function(z) z[fields])))
  ylim <- extendrange(yy, f = .12)
  ticks <- pretty(ylim, n = 4)
  ticks <- ticks[ticks >= ylim[1] & ticks <= ylim[2]]
  times <- c(1, seq(120, 720, 120))
  ink <- "#1C3043"
  muted <- "#475E72"
  colors <- c(ink, "#008079", "#BA4E12")
  styles <- c("43", "solid", "13")
  widths <- c(2, 2.3, 2.4)
  titles <- c("Persistent only", "Changing only", "Both components")
  draw <- function() {
    on.exit(grDevices::dev.off())
    layout(matrix(1:4, ncol = 1L), heights = c(.62, 1, 1, 1.21))
    par(cex = .9, mar = c(0, 0, 0, 0), fg = ink, col = ink, xaxs = "i", yaxs = "i", lend = "round")
    plot.new()
    plot.window(c(0, 1), c(0, 1))
    text(.025, .67, "Lag coefficients during training", adj = 0, font = 2, cex = 1.45)
    text(.025, .28, "One simulated panel, first active link of each type", adj = 0, cex = .93, col = muted)
    x <- c(.532, .652, .831)
    segments(x, .49, x + .048, .49, col = colors, lty = styles, lwd = widths)
    text(x + .057, .49, c("Truth", "M6 (full)", "M2 (static)"), adj = 0, cex = .9)
    for (j in seq_along(rows)) {
      z <- rows[[j]]
      par(mar = c(if (j == 3L) 3.15 else 1.15, 12.5, .25, 1.6))
      plot.new()
      plot.window(c(1, 720), ylim)
      abline(v = times, h = ticks, col = "#E2E9ED", lwd = .7)
      abline(h = 0, col = "#A5B4C1", lwd = 1)
      axis(2, ticks, las = 1, cex.axis = .8, col.axis = muted, tick = FALSE, line = -.5)
      if (j == 3L) {
        axis(1, times, tick = FALSE, col.axis = muted, cex.axis = .85, line = -.5)
        mtext("Training time", side = 1, line = 1.75, cex = .92)
      }
      text(grconvertX(.025, from = "ndc"), mean(ylim) + .09 * diff(ylim), titles[j], adj = 0, font = 2, cex = 1, xpd = NA)
      text(grconvertX(.025, from = "ndc"), mean(ylim) - .10 * diff(ylim), gsub("->", "to", ids[j], fixed = TRUE),
           adj = 0, cex = .92, col = muted, xpd = NA)
      for (k in c(2, 3, 1)) lines(z$time, z[[fields[k]]], lwd = widths[k],
                                 lty = styles[k], col = colors[k])
    }
  }
  stem <- sub("[.](pdf|png)$", "", file, ignore.case = TRUE)
  files <- paste0(stem, c(".pdf", ".png"))
  grDevices::pdf(files[1], width = 11, height = 7, useDingbats = FALSE)
  draw()
  grDevices::png(files[2], width = 11, height = 7, units = "in", res = 180,
                 type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
  draw()
  invisible(files)
}
