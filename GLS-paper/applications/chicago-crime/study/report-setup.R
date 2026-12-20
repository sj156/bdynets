knitr::opts_chunk$set(echo = FALSE, message = FALSE, error = FALSE,
  fig.width = 9, fig.height = 3.6, dpi = 150, out.width = "100%", fig.align = "center")
read_table <- function(name) {
  read.csv(file.path(params$path, paste0(name, ".csv")), stringsAsFactors = FALSE,
           check.names = FALSE)
}
fmt <- function(x, digits = 3) {
  ifelse(is.finite(x), formatC(x, format = "f", digits = digits, big.mark = ","), "—")
}
signed <- function(x, digits = 3) {
  z <- round(x, digits)
  ifelse(is.finite(z) & z > 0, paste0("+", fmt(z, digits)), fmt(z, digits))
}
percent <- function(x) ifelse(is.finite(x), paste0(fmt(100 * x, 1), "%"), "—")
show_table <- function(...) {
  tab <- data.frame(..., check.names = FALSE, stringsAsFactors = FALSE)
  cat("\n\n<div class='table-wrap'>\n", knitr::kable(tab, format = "html",
      align = c("l", rep("r", ncol(tab) - 1L)), row.names = FALSE, escape = TRUE),
      "\n</div>\n\n", sep = "")
}
ink <- "#193247"
teal <- "#00685F"
rust <- "#A54615"
grid_col <- "#DDE5EA"
plot_style <- function() {
  par(mar = c(2.2, 4.7, 2.15, 0.7), mgp = c(2.5, .5, 0), tcl = 0, las = 1,
      col.axis = ink, col.lab = ink, col.main = ink, family = "sans", bty = "n",
      cex.axis = .93, cex.lab = .97, xaxs = "i")
}
models <- c("GLS", "Adaptive GLS", "GLSS")
colors <- c(ink, teal, rust)
settings <- read_table("settings")
scores <- read_table("scores")
monthly <- read_table("monthly")
diagnostics <- read_table("diagnostics")
chains <- read_table("chains")
dss <- read_table("dss")
paired <- read_table("paired")
optional <- function(name) {
  if (file.exists(file.path(params$path, paste0(name, ".csv")))) read_table(name) else data.frame()
}
focal <- optional("focal")
identity_effect <- optional("identity")
stopifnot(nrow(settings) == 1L, nrow(dss) > 0L, sum(dss$one_se) == 1L)
short <- !tolower(settings$profile) %in% c("full", "publication")
annual <- scores[scores$year == 2015, ]
stopifnot(nrow(annual) == 3L, setequal(annual$model, models), all(annual$cells == 6624))
annual <- annual[match(models, annual$model), ]
by_month <- function(data, model) {
  m <- data[data$model == model & substr(data$month, 1, 4) == "2015", , drop = FALSE]
  m <- m[order(m$month), , drop = FALSE]
  stopifnot(nrow(m) == 12L, identical(substr(m$month, 1, 7), sprintf("2015-%02d", 1:12)))
  m
}
series <- lapply(models, function(m) by_month(monthly, m))
delta <- vapply(series[-1], function(x) x$RMSE - series[[1]]$RMSE, numeric(12))
selected <- which(dss$one_se)
chosen <- dss[selected, ]
best <- which.min(dss$validation_loss)
path_labels <- c("Selected", "Minimum loss", "Own histories only", "All terms")
path_rows <- c(selected, best, which.min(dss$n_selected_neighbors), which.max(dss$n_selected_neighbors))
path_i <- unique(path_rows)
path_summary <- dss[path_i, ]
path_summary$decision <- vapply(path_i, function(i) paste(path_labels[path_rows == i], collapse = " / "), "")
chain_range <- function(name) {
  x <- chains$RMSE[chains$model == name]
  if (!length(x) || !all(is.finite(x))) return("—")
  paste(fmt(range(x)), collapse = " to ")
}
flag <- function(d) {
  !is.finite(d$rhat) | !is.finite(d$ess) | !is.finite(d$ess_tail) |
    d$rhat > 1.01 | d$ess < 400 | d$ess_tail < 400
}
diagnostics <- diagnostics[diagnostics$model %in% models[1:2], ]
diagnostics <- diagnostics[order(match(diagnostics$model, models), diagnostics$what), ]
stopifnot(setequal(diagnostics$model, models[1:2]))
flagged <- sum(flag(diagnostics))
changes <- annual$RMSE[2:3] - annual$RMSE[1]
component <- annual$group_mean_RMSE[1]^2 - annual$group_mean_RMSE[2]^2
within_change <- annual$within_group_RMSE[1]^2 - annual$within_group_RMSE[2]^2
decomposition <- if (component > 0 && within_change > 0) {
  paste0("Both components fell for Adaptive GLS. Group means account for ",
         percent(component / (component + within_change)), " of the decrease in mean squared error.")
} else if (component < 0 && within_change < 0) {
  "Both components of mean squared error rose for Adaptive GLS."
} else {
  paste0("For Adaptive GLS versus GLS, the group mean contribution to mean squared error changed by ",
         signed(-component, 4), " and the within-group contribution by ", signed(-within_change, 4), ".")
}
