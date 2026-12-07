#' Arrange edge or node time series around a network map
#'
#' The supplied map determines the spatial units and aggregation period. For
#' example, use total flow per directed edge or total departures per node.
#' Match map highlights to the identifiers in `series$id` using `colours`.
#'
#' @param map A ggplot or grid grob showing the network.
#' @param series Data frame with `id` (edge or node), `time` (numeric, Date,
#'   or POSIXct), and numeric `value`. Optional numeric `lower` and `upper`
#'   give pointwise band limits. Optional numeric `observed` values are drawn
#'   as solid black dots above the line and band. Optional `outer_lower` and
#'   `outer_upper` draw a second, lighter band behind the first (for example,
#'   a count prediction interval surrounding an intensity credible interval). Each id/time combination must be unique.
#'   Missing values are permitted within trajectories.
#' @param left,right Character vectors of IDs, ordered top to bottom.
#'   By default, alternating IDs go on opposite sides. If one side is
#'   specified, remaining IDs go on the other side.
#' @param colours,labels Optional named vectors keyed by ID for the map-matched
#'   panel colours and titles. Defaults are a qualitative palette and the IDs.
#' @param shared_y TRUE for a common vertical range, FALSE for independent
#'   ranges, or `"row"` for matched left and right panels in each row.
#' @param panel_key Optional grid grob drawn in a strip below the first left
#'   panel title. Paired panels reserve equal space for this strip.
#' @param time_scale Optional ggplot2 x scale, for example a datetime scale with
#'   weekday labels. Applied to every series panel.
#' @param side_titles Optional two-element character vector giving left and right headings.
#' @param map_width Fraction of total width assigned to the central map.
#' @param compact_axes Use outer tick labels, row spacing and bottom-row time labels.
#' @param family Font family for headings, axes and attribution.
#' @param attribution Optional map credit beneath the figure.
#' @param coverage_colours Optional two colours for observed values inside and outside
#'   the inclusive outer interval. Requires observed values and both outer bounds.
#' @return A grid grob. Draw with `grid::grid.draw()` or save with
#'   `ggplot2::ggsave(plot = ...)`. Each side is centered vertically.
#' @examples
#' nodes <- data.frame(id = c("A", "B"), x = 1:2, y = c(2, 1))
#' cols <- c(A = "#0072B2", B = "#D55E00")
#' map <- ggplot2::ggplot(nodes, ggplot2::aes(x, y, colour = id)) +
#'   ggplot2::geom_point(size = 4) + ggplot2::scale_colour_manual(values = cols) +
#'   ggplot2::theme_void() + ggplot2::theme(legend.position = "none")
#' visits <- data.frame(id = rep(nodes$id, each = 3), time = rep(1:3, 2),
#'                      value = c(1, 5, 2, 3, 2, 6))
#' grid::grid.draw(traffic_map_series(map, visits, colours = cols))
#' @export
traffic_map_series <- function(map, series, left = NULL, right = NULL,
                               colours = NULL, labels = NULL, shared_y = TRUE,
                               map_width = 0.40, side_titles = NULL, time_scale = NULL,
                               panel_key = NULL, family = "", attribution = NULL,
                               coverage_colours = NULL, compact_axes = FALSE) {
  if (inherits(map, "ggplot")) map <- ggplot2::ggplotGrob(map)
  if (!grid::is.grob(map)) stop("map must be a ggplot or grid grob")
  if (!is.data.frame(series) || !all(c("id", "time", "value") %in% names(series)))
    stop("series must contain id, time and value")
  ids <- unique(as.character(series$id))
  if (!length(ids) || anyNA(ids) || any(!nzchar(ids))) stop("Supply nonempty series IDs")
  series$id <- as.character(series$id)
  if (!(is.numeric(series$time) || inherits(series$time, c("Date", "POSIXct"))) ||
      any(!is.finite(as.numeric(series$time))) || anyDuplicated(series[c("id", "time")]))
    stop("Each id needs unique, finite numeric, Date or POSIXct times")
  band <- any(c("lower", "upper") %in% names(series))
  measures <- if (band) c("value", "lower", "upper") else "value"
  outer_band <- any(c("outer_lower", "outer_upper") %in% names(series))
  if (outer_band) measures <- c(measures, "outer_lower", "outer_upper")
  if ("reference" %in% names(series)) measures <- c(measures, "reference")
  if ("observed" %in% names(series)) measures <- c(measures, "observed")
  if (!all(measures %in% names(series)) ||
      !all(vapply(series[measures], is.numeric, logical(1))) ||
      any(vapply(series[measures], function(x) any(is.infinite(x)), logical(1))))
    stop("Supply numeric values and, for a band, both lower and upper")
  if (band && any(series$lower > series$upper, na.rm = TRUE)) stop("lower exceeds upper")
  if (outer_band && any(series$outer_lower > series$outer_upper, na.rm = TRUE))
    stop("outer_lower exceeds outer_upper")
  if (!is.null(coverage_colours) && (length(coverage_colours) != 2L ||
      !outer_band || !"observed" %in% names(series)))
    stop("Coverage colours require two colours, observed values and outer bounds")
  by_row <- identical(shared_y, "row")
  if (!by_row && (!is.logical(shared_y) || length(shared_y) != 1L || is.na(shared_y)))
    stop('shared_y must be TRUE, FALSE or "row"')
  if (!is.null(panel_key) && !grid::is.grob(panel_key)) stop("panel_key must be a grid grob")
  if (!is.numeric(map_width) || length(map_width) != 1L ||
      !is.finite(map_width) || map_width <= 0 || map_width >= 1) stop("Invalid map_width")
  if (is.null(left) && is.null(right)) left <- ids[seq(1, length(ids), by = 2)]
  if (is.null(left)) left <- setdiff(ids, right)
  if (is.null(right)) right <- setdiff(ids, left)
  if (by_row && length(left) != length(right)) stop("Row scaling needs paired columns")
  panel_ids <- c(left, right)
  if (!setequal(panel_ids, ids) || anyDuplicated(panel_ids))
    stop("left and right must partition the series IDs")
  if (is.null(colours)) colours <- stats::setNames(grDevices::hcl.colors(length(ids), "Dark 3"), ids)
  if (is.null(labels)) labels <- stats::setNames(ids, ids)
  if (anyNA(colours[ids]) || anyNA(labels[ids])) stop("Name colours and labels by series ID")
  xlim <- range(series$time)
  yrange <- function(data) {
    y <- unlist(data[measures], use.names = FALSE)
    if (!any(is.finite(y))) stop("No finite values to plot")
    range(y, finite = TRUE)
  }
  if (!is.null(side_titles) && (!is.character(side_titles) || length(side_titles) != 2L || anyNA(side_titles)))
    stop("side_titles must give left and right headings")
  body_height <- if (is.null(side_titles)) 1 else .91
  side_width <- (1 - map_width) / 2
  center <- grid::grobTree(map, vp = grid::viewport(x = .5, width = map_width))
  plots <- list(center)
  footer <- if (is.null(attribution)) 0 else .045
  if (!is.null(attribution)) plots[[2L]] <- grid::textGrob(attribution, y = .017,
    gp = grid::gpar(fontfamily = family, fontsize = 7))
  rows <- max(length(left), length(right))
  for (side in c("left", "right")) {
    keys <- if (side == "left") left else right
    side_x <- if (side == "left") side_width / 2 else 1 - side_width / 2
    if (compact_axes) side_x <- .5 + .95 * (side_x - .5)
    if (length(keys) && !is.null(side_titles)) {
      heading <- side_titles[if (side == "left") 1L else 2L]
      plots[[length(plots) + 1L]] <- grid::textGrob(heading, x = side_x, y = .965,
        gp = grid::gpar(fontfamily = family, fontface = "bold", fontsize = 10))
    }
    for (i in seq_along(keys)) {
      id <- keys[i]
      d <- series[series$id == id, , drop = FALSE]
      d <- d[order(d$time), , drop = FALSE]
      col <- unname(colours[id])
      g <- ggplot2::ggplot(d, ggplot2::aes(x = .data$time, y = .data$value))
      if (outer_band) g <- g + ggplot2::geom_ribbon(
        ggplot2::aes(ymin = .data$outer_lower, ymax = .data$outer_upper), fill = col, alpha = .32)
      if (band) g <- g + ggplot2::geom_ribbon(
        ggplot2::aes(ymin = .data$lower, ymax = .data$upper), fill = col, alpha = if (outer_band) .68 else .23)
      if ("reference" %in% names(d)) g <- g + ggplot2::geom_line(
        ggplot2::aes(y = .data$reference), colour = "#242424", linetype = "dashed", linewidth = .45)
      limits <- if (by_row) {
        yrange(series[series$id %in% c(left[i], right[i]), , drop = FALSE])
      } else yrange(if (shared_y) series else d)
      ticks <- pretty(limits, n = if (by_row) 3 else 4)
      key_row <- i == 1L && length(left) && !is.null(panel_key)
      if (compact_axes && limits[1] >= 0) {
        top <- max(1, limits[2])
        magnitude <- 10^floor(log10(top/2))
        candidates <- magnitude * c(1,1.5,2,2.5,3,4,5,6,8,10)
        ticks <- (0:2) * min(candidates[2*candidates >= top])
        limits <- range(ticks)
      }
      if (key_row) {
        span <- diff(limits)
        if (span == 0) span <- max(1, abs(limits[1]))
        data_top <- limits[2]
        limits[2] <- data_top + .47 * span
      }
      g <- g + ggplot2::geom_line(colour = col, linewidth = .45) +
        ggplot2::coord_cartesian(xlim = xlim, ylim = limits) +
        ggplot2::scale_y_continuous(position = side, breaks = ticks) +
        ggplot2::labs(title = unname(labels[id]), x = NULL, y = NULL) +
        ggplot2::theme_classic(base_size = 8, base_family = family) +
        ggplot2::theme(axis.text = ggplot2::element_text(size = 8),
                       plot.title = ggplot2::element_text(size = 10, colour = col, face = "bold"),
                       plot.margin = ggplot2::margin(4, 2, 4, 2))
      if (by_row || compact_axes) {
        g <- g + ggplot2::theme(plot.title = ggplot2::element_text(hjust = .5),
                                axis.line.y = ggplot2::element_blank(),
                                axis.line.x = ggplot2::element_line(colour = "#b6c1c4"),
                                axis.ticks = ggplot2::element_blank())
        if (i < rows) g <- g + ggplot2::theme(axis.text.x = ggplot2::element_text(colour = "transparent"))
      }
      if (key_row && side == "left") g <- g + ggplot2::annotation_custom(
        panel_key, xmin = -Inf, xmax = Inf, ymin = data_top, ymax = limits[2])
      if (!is.null(time_scale)) g <- g + time_scale
      if ("observed" %in% names(d)) {
        point_colour <- if (is.null(coverage_colours)) "black" else
          coverage_colours[1L + as.integer(d$observed < d$outer_lower | d$observed > d$outer_upper)]
        g <- g + ggplot2::geom_point(ggplot2::aes(y = .data$observed),
          shape = 16, size = 1.25, colour = point_colour, na.rm = TRUE)
      }
      vp <- grid::viewport(x = side_x,
                           y = footer + (body_height - footer) * (.5 + ((length(keys) + 1) / 2 - i) / rows),
                           width = side_width, height = (body_height - footer) / rows * if (compact_axes) .90 else 1)
      plots[[length(plots) + 1L]] <- grid::grobTree(ggplot2::ggplotGrob(g), vp = vp)
    }
  }
  do.call(grid::grobTree, plots)
}
