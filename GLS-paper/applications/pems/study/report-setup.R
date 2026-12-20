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
settings <- read_table("settings")
scores <- read_table("scores")
daily <- read_table("by_date")
station <- read_table("by_station")
diagnostics <- read_table("diagnostics")
dss <- read_table("dss")
stopifnot(nrow(settings) == 1L, settings$sites %in% c(12, 184), nrow(dss) > 0L,
          sum(dss$one_se) == 1L, sum(dss$minimum) == 1L)
full <- settings$sites == 184L
test_size <- 288L * settings$sites
validation_size <- if (full) 52127L else 3456L
cross <- if (full) 508L else 38L
order_methods <- function(z) {
  stopifnot(nrow(z) == 3L, setequal(z$model, models), length(unique(z$cells)) == 1L)
  z[match(models, z$model), , drop = FALSE]
}
by_scope <- function(s) order_methods(scores[scores$scope == s, ])
main <- by_scope("All")
subsets <- c("Morning", "Clean history", if (full) "Pilot targets")
other <- do.call(rbind, lapply(subsets, by_scope))
n <- main$cells[1L]
excluded <- test_size - n
by_detector <- function(m) {
  a <- station[station$model == m, ]
  a[order(a$segment), ]
}
sites <- lapply(models, by_detector)
stopifnot(all(vapply(sites, function(z)
  nrow(z) == settings$sites && !anyDuplicated(z$segment) &&
  identical(z$segment, sites[[1]]$segment) && identical(z$cells, sites[[1]]$cells) &&
  sum(z$cells) == n, TRUE)))
valid <- sites[[1]]$cells > 0L
no_test <- sites[[1]]$segment[!valid]
dates <- sort(unique(daily$day))
stopifnot(length(dates) == 3L, sum(valid) == main$sites[1])
days <- lapply(dates, function(d) order_methods(daily[daily$day == d, ]))
day_score <- function(k) vapply(days, function(x) x[[k]], numeric(3))
rmse <- day_score("RMSE")
mae <- day_score("MAE")
daily_n <- day_score("cells")[1, ]
stopifnot(sum(daily_n) == n, max(abs(sqrt(c((rmse^2) %*% daily_n) / n) - main$RMSE)) < 1e-5)
gap <- main$RMSE[-1] - main$RMSE[1L]
chosen <- dss[dss$one_se, ]
i <- c(which(dss$one_se), which(dss$minimum), which.min(dss$n_selected_neighbors),
       which.max(dss$n_selected_neighbors))
label <- c("Selected", "Minimum loss", "Own only", "All terms")
path <- dss[unique(i), ]
path$decision <- vapply(unique(i), function(k) paste(label[i == k], collapse = " / "), "")
diagnostics$model[diagnostics$model == "gls"] <- "GLS"
diagnostics$model[diagnostics$model == "adaptive_gls"] <- "Adaptive GLS"
diagnostics <- diagnostics[diagnostics$model %in% models[1:2], ]
stopifnot(setequal(diagnostics$model, models[1:2]))
review <- with(diagnostics, !is.finite(rhat) | !is.finite(ess) | rhat > 1.01 | ess < 400 |
                          frozen_chains > 0)
metrics_table <- function(a) {
  show_table(Method = a$model, RMSE = fmt(a$RMSE, 2), MAE = fmt(a$MAE, 2), NLPD = fmt(a$NLPD, 3),
             "95% coverage" = percent(a$coverage95), "Mean width" = fmt(a$width95, 2))
}
