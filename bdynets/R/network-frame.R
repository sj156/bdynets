#' Prepare a fixed layout for plotting a network over time
#' @param x A network_panel() with node or edge observations, or a prepared
#'   trafficmap_data object. Panel coordinates are used as supplied. When absent,
#'   nodes are placed on a circle in input order. Road inputs retain their paths.
#' @param map Optional named list of geographic paths for an edge panel. Names are edge IDs. Each path is a numeric matrix with longitude and latitude columns in that order (degrees). Prepared traffic data already includes its map.
#' @return A prepared view for plot_network_frame().
#' @export
prepare_network_view <- function(x, map = NULL) {
  if (inherits(x, "trafficmap_data")) {
    if (!is.null(map)) stop("Prepared traffic data already supplies its map")
    return(prepare_road_view(x))
  }
  if (!inherits(x, "bdynets_panel")) stop("Supply a network panel or prepared traffic data")
  if (!is.null(map)) {
    if (x$unit_type != "edge") stop("Road paths require edge observations")
    if (!is.list(map) || is.null(names(map)) || anyDuplicated(names(map)) ||
        !all(x$unit_ids %in% names(map))) stop("Supply a path named for each observed edge ID")
    geometry <- map[x$unit_ids]
    valid <- vapply(geometry, function(g) {
      is.matrix(g) && is.numeric(g) && ncol(g) == 2L && nrow(g) >= 2L &&
        all(is.finite(g)) && all(abs(g[, 1]) <= 180) && all(abs(g[, 2]) < 90)
    }, logical(1))
    if (!all(valid)) stop("Invalid longitude/latitude path for edge ", names(geometry)[which(!valid)[1]])
    return(.prepare_path_view(geometry, x$values, format(x$time), x$unit))
  }
  nodes <- x$network$nodes
  if (is.null(nodes$x)) {
    angle <- 2 * pi * (seq_len(nrow(nodes)) - 1) / nrow(nodes)
    x$network$nodes$x <- cos(angle)
    x$network$nodes$y <- sin(angle)
  }
  view <- network_view_data(x)
  from <- match(view$edges$from, nodes$node_id)
  to <- match(view$edges$to, nodes$node_id)
  view$segments <- data.frame(x = view$nodes$x[from], y = view$nodes$y[from],
                              xend = view$nodes$x[to], yend = view$nodes$y[to])
  class(view) <- "bdynets_plot_view"
  view
}

#' Plot node or edge values at one time point
#' @param view Result of prepare_network_view().
#' @param index One-based time index.
#' @return A ggplot with a common colour scale across frames. Straight segments
#'   join panel nodes. Reciprocal edges may overlap and self-loops have zero length.
#' @export
plot_network_frame <- function(view, index = 1L) {
  if (!inherits(view, "bdynets_plot_view")) return(plot_road_frame(view, index))
  stopifnot(is.numeric(index), length(index) == 1L, index %in% seq_len(nrow(view$values)))
  nodes <- view$nodes
  edges <- view$segments
  arrow <- if (view$directed) grid::arrow(length = grid::unit(2, "mm"))
  p <- ggplot2::ggplot()
  endpoints <- ggplot2::aes(x, y, xend = xend, yend = yend)
  if (view$unit_type == "edge") {
    edges$value <- view$values[index, match(view$edges$edge_id, view$unit_ids)]
    endpoints$colour <- ggplot2::aes(colour = value)$colour
    p <- p + ggplot2::geom_segment(endpoints, data = edges, arrow = arrow) +
      ggplot2::geom_point(ggplot2::aes(x, y), data = nodes, size = 1)
  } else {
    nodes$value <- view$values[index, match(nodes$node_id, view$unit_ids)]
    p <- p + ggplot2::geom_segment(endpoints, data = edges, arrow = arrow, colour = "grey75") +
      ggplot2::geom_point(ggplot2::aes(x, y, colour = value), data = nodes, size = 3)
  }
  p + ggplot2::scale_colour_viridis_c(limits = view$limits, na.value = "grey70") +
    ggplot2::coord_equal() + ggplot2::theme_void() +
    ggplot2::labs(title = paste(view$measure, format(view$time[index])), colour = view$unit)
}

#' @rdname prepare_network_view
#' @export
network_plot_data <- prepare_network_view

#' @rdname plot_network_frame
#' @export
network_frame_plot <- plot_network_frame
