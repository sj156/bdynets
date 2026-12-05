# Interpret the same June–July fit used to initialize August forecasting.
divvy_case_study <- function(fit, pairs, edges, times, counts, budget) {
  chain <- bdynets:::.gls_general_chain_ids(fit)
  take <- unlist(lapply(split(seq_along(chain), chain), function(idx) {
    idx[round(seq(1, length(idx), length.out = min(length(idx), budget %/% 10L)))]
  }), use.names = FALSE)
  draws <- bdynets:::.gls_general_draw_fields(fit, take,
    c("B", "L", "beta_path", "theta_average", "amplitude"))
  route <- paste(edges$origin_display_name, edges$destination_display_name, sep = " → ")
  interval <- function(x, p) apply(x, 2, quantile, probs = p, names = FALSE)
  neighbors <- data.frame(source = edges$Edge[pairs$source], target = edges$Edge[pairs$target],
    source_route = route[pairs$source], target_route = route[pairs$target], lag = pairs$lag,
    mean_theta = colMeans(draws$theta_average), lower = interval(draws$theta_average, .025),
    upper = interval(draws$theta_average, .975), rms_theta = colMeans(draws$amplitude),
    prob_positive_average = colMeans(draws$theta_average > 0))
  write.csv(neighbors, "neighbor-effects.csv", row.names = FALSE)
  # Select the busiest target using training counts. Show its three strongest
  # distinct incoming OD series, each at its highest posterior RMS lag.
  target <- which.max(colSums(counts))
  ii <- which(pairs$target == target & pairs$source != target)
  ii <- ii[order(neighbors$rms_theta[ii], decreasing = TRUE)]
  ii <- head(ii[!duplicated(pairs$source[ii])], 3)
  stopifnot(length(ii) > 0L)
  paths <- lapply(ii, function(i) {
    theta <- matrix(draws$B[,i], length(take), length(times))
    for (k in seq_len(dim(draws$L)[3]))
      theta <- theta + draws$L[,i,k] * draws$beta_path[,,k]
    stopifnot(max(abs(rowMeans(theta) - draws$theta_average[,i])) < 1e-7)
    data.frame(timestamp = times, source = neighbors$source[i], target = neighbors$target[i],
      lag = pairs$lag[i], mean_theta = colMeans(theta), lower = interval(theta,.025),
      upper = interval(theta,.975))
  })
  paths <- do.call(rbind, paths)
  write.csv(paths, "smoothed-theta.csv", row.names = FALSE)
  paths$time <- as.POSIXct(paths$timestamp, tz = "UTC")
  paths$panel <- paste(paths$source, "to", paths$target, "| lag", paths$lag)
  g <- ggplot2::ggplot(paths, ggplot2::aes(time, mean_theta)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey65") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), fill = "#98ced0") +
    ggplot2::geom_line(colour = "#154e5b") + ggplot2::facet_grid(panel ~ .) +
    ggplot2::labs(x = NULL, y = "Smoothed lag coefficient", subtitle = route[target],
      caption = "June–July workdays. Bands are pointwise 95% posterior intervals.") +
    ggplot2::theme_minimal()
  ggplot2::ggsave("smoothed-theta.pdf", g, width = 8, height = 5.5, device=grDevices::cairo_pdf)
}
