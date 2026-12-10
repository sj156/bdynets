script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
project <- dirname(dirname(normalizePath(gsub("~+~"," ",script,fixed=TRUE))))
out <- if (length(commandArgs(TRUE))) normalizePath(commandArgs(TRUE)[1]) else file.path(Sys.getenv("PEMS_RESULTS_DIR",file.path(project,"results")),"workday_lag1_480_grid8_n20000_b15000/paper_figure")
scores <- read.csv(file.path(out, "pems-five-measures.csv"))
scores <- scores[order(match(scores$Method, c("GLS", "GLSS (path)", "GLSS (edgewise)",
                       "Graph WaveNet", "PNAR(1)", "PNAR(2)", "sa-PGSS"))), ]
metrics <- c("RMSE", "MAE", "NLP", "Coverage90", "Width90")
headers <- c("RMSE", "MAE", "NLP", "90% coverage", "90% width")
maxima <- c(150, 100, 20, 100, 300)
limits <- pmax(maxima, vapply(metrics, function(m) max(scores[[m]]), numeric(1)))
n <- nrow(scores)
draw <- function() {
  par(mar = rep(0, 4), family = "sans", xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(c(0, 7.5), c(0, n + 1.35))
  ink <- "#1D3546"; gray <- "#617583"; rule <- "#CFD8DD"; blue <- "#176587"
  row_y <- rev(seq_len(n)) - 0.22
  for (r in seq_len(n)) {
    if (startsWith(scores$Method[r], "GLS"))
      rect(0, row_y[r] - 0.4, 7.5, row_y[r] + 0.55, col = "#EFF5F7", border = NA)
  }
  text(.03, n + .67, "Method", adj = 0, font = 2, col = ink)
  text(.03, row_y + .08, scores$Method, adj = 0, col = ink, cex = .95)
  abline(h = n + .25, col = rule)
  for (j in seq_along(metrics)) {
    left <- 1.63 + (j - 1) * 1.17
    right <- left + .91
    vals <- scores[[metrics[j]]]
    text((left + right)/2, n + .67, headers[j], font = 2, col = ink, cex = .93)
    colors <- ifelse(startsWith(scores$Method, "GLS"), blue, gray)
    digits <- if (metrics[j] == "Coverage90") "%.2f%%" else "%.2f"
    text((left + right)/2, row_y + .18, sprintf(digits, vals), col = ink)
    segments(left, row_y - .13, right, row_y - .13, col = rule, lwd = 1.4)
    x <- left + (right - left) * vals / limits[j]
    segments(left, row_y - .13, x, row_y - .13, col = colors, lwd = 2.5)
    if (metrics[j] == "Coverage90") {
      target <- left + (right - left) * .90
      segments(target, row_y - .23, target, row_y - .03, col = "#A04416", lwd = 1.3)
    }
  }
}
stem <- file.path(out, "pems-five-measures")
pdf(paste0(stem, ".pdf"), width = 7.15, height = (n + 1.35)*.36,
    pointsize = 11, useDingbats = FALSE)
draw(); invisible(dev.off())
png(paste0(stem, ".png"), width = 7.15, height = (n + 1.35)*.36,
    units = "in", res = 200, pointsize = 11, type = "cairo")
draw(); invisible(dev.off())
