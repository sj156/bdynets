#' Build a common network visualization payload
#' @param x A bdynets_panel.
#' @param layout Layout method passed to [network_layout()] when positions
#'   are absent.
#' @return Versioned list of geometry, time, values, observation mask and measurement
#'   metadata. Values are time by unit; NA remains missing. Limits span all frames.
#'   This payload does not infer model adjacency or transform coordinates.
#' @export
network_view_data <- function(x, layout = c("auto", "kk", "circle")) {
  if(!inherits(x,'bdynets_panel')) stop('Invalid panel')
  net <- network_layout(x$network, layout)
  finite <- x$values[is.finite(x$values)]
  limits <- if(length(finite)) range(finite) else c(0,1)
  payload <- list(schema_version=1L,nodes=net$nodes,edges=net$edges,directed=net$directed,crs=net$crs,
       unit_type=x$unit_type,unit_ids=x$unit_ids,time=x$time,values=x$values,
       observed=!is.na(x$values),limits=limits,measure=x$measure,unit=x$unit,
       aggregation=x$aggregation,provenance=x$provenance)
  attr(payload, "schematic_layout") <- attr(net, "schematic_layout")
  payload
}

.network_canvas <- function(nodes, main, schematic, ..., axes = !schematic) {
  yr <- range(nodes$y)
  padding <- max(diff(yr), 1e-6)
  graphics::plot(nodes$x, nodes$y, type = "n", xlab = if (schematic) "" else "x",
    ylab = if (schematic) "" else "y", main = main, asp = 1,
    ylim = c(yr[1], yr[2] + .45 * padding), axes = axes, ...)
}

.network_draw_edges <- function(nodes, edges, directed, color, width) {
  from <- match(edges$from, nodes$node_id)
  to <- match(edges$to, nodes$node_id)
  color <- rep_len(color, nrow(edges))
  straight <- which(nodes$x[from] != nodes$x[to] | nodes$y[from] != nodes$y[to])
  if (length(straight)) {
    a <- from[straight]
    b <- to[straight]
    if (directed) {
      graphics::arrows(nodes$x[a], nodes$y[a], nodes$x[b], nodes$y[b],
        col = color[straight], lwd = width, length = .08)
    } else {
      graphics::segments(nodes$x[a], nodes$y[a], nodes$x[b], nodes$y[b],
        col = color[straight], lwd = width)
    }
  }
  loops <- which(from == to)
  if (length(loops)) {
    radius <- min(diff(graphics::par("usr")[1:2]), diff(graphics::par("usr")[3:4])) * .025
    graphics::symbols(nodes$x[from[loops]] + radius, nodes$y[from[loops]] + radius,
      circles = rep(radius, length(loops)), inches = FALSE, add = TRUE, fg = color[loops], lwd = width)
  }
}

.network_draw_labels <- function(nodes, node_labels, schematic) {
  show <- if (is.null(node_labels)) schematic && nrow(nodes) <= 30L else isTRUE(node_labels)
  if (show) {
    labels <- if (is.null(nodes$label)) nodes$node_id else nodes$label
    graphics::text(nodes$x, nodes$y, labels, pos = 3, offset = .45, cex = .8)
  }
}

#' Draw network topology
#'
#' Shows the supplied nodes and links. The layout is calculated when needed.
#' @param x A bdynets_network.
#' @param main Plot title.
#' @param ... Additional arguments passed to the base plot canvas.
#' @param layout Layout method passed to [network_layout()].
#' @param node_labels Show node labels. The default labels schematic diagrams
#'   with up to 30 nodes.
#' @return Invisibly, the network with its drawing positions.
#' @export
plot.bdynets_network <- function(x, main = "Network", ...,
    layout = c("auto", "kk", "circle"), node_labels = NULL) {
  network <- network_layout(x, layout)
  nodes <- network$nodes
  schematic <- !is.null(attr(network, "schematic_layout"))
  .network_canvas(nodes, main, schematic, ...)
  .network_draw_edges(nodes, network$edges, network$directed, "#66798b", 1.5)
  graphics::points(nodes$x, nodes$y, pch = 21, bg = "white", col = "#173e60")
  .network_draw_labels(nodes, node_labels, schematic)
  invisible(network)
}

#' Plot a frame through the shared visualization interface
#' @param x A bdynets_panel.
#' @param time_index One-based frame index.
#' @param main Optional title.
#' @param ... Additional arguments passed to the base plot canvas.
#' @param color_center Optional numeric midpoint for a symmetric color scale.
#'   The distance from the midpoint to the farthest observation across the
#'   complete panel sets both ends of the scale.
#' @param layout Layout method passed to [network_layout()].
#' @param node_labels Show node labels. The default labels schematic diagrams
#'   with up to 30 nodes.
#' @return Invisibly the visualization payload. Missing observations are gray;
#'   all frames share node positions and color limits. Diagrams use supplied
#'   or schematic coordinates without a map projection or basemap.
#' @export
plot.bdynets_panel <- function(x,time_index=1L,main=NULL,...,color_center=NULL,
    layout = c("auto", "kk", "circle"), node_labels = NULL) {
  p <- network_view_data(x, layout)
  if(length(time_index)!=1L || !is.finite(time_index) || time_index!=floor(time_index) ||
      time_index<1 || time_index>nrow(p$values)) stop('Invalid time_index')
  anchors <- c('#2166ac','#f7f7f7','#b2182b')
  v <- p$values[time_index,]
  if (is.null(color_center)) {
    limits <- p$limits
    palette <- grDevices::colorRampPalette(anchors)(64)
    span <- diff(limits)
    idx <- if (span == 0) rep(32L, length(v)) else 1L + floor(63 * (v - limits[1]) / span)
    labels <- c(paste('Min', format(limits[1]), p$unit),
                paste('Max', format(limits[2]), p$unit))
    legend_colors <- palette[c(1L, 64L)]
  } else {
    if (!is.numeric(color_center) || length(color_center) != 1L || !is.finite(color_center))
      stop('color_center must be one finite number')
    radius <- max(abs(p$limits - color_center))
    palette <- grDevices::colorRampPalette(anchors)(65)
    idx <- if (radius == 0) rep(33L, length(v)) else 33L + round(32 * ((v - color_center) / radius))
    legend_index <- if (radius == 0) 33L else c(1L, 33L, 65L)
    legend_values <- if (radius == 0) color_center else color_center + c(-radius, 0, radius)
    labels <- paste(format(legend_values, trim = TRUE), p$unit)
    legend_colors <- palette[legend_index]
  }
  colors <- rep('#999999', length(v))
  colors[!is.na(v)] <- palette[idx[!is.na(v)]]
  nodes <- p$nodes; edges <- p$edges
  if(is.null(main)) main <- paste(p$measure,format(p$time[time_index]))
  schematic <- !is.null(attr(p, "schematic_layout"))
  .network_canvas(nodes, main, schematic, ...)
  .network_draw_edges(nodes, edges, p$directed, "grey85", 1)
  if (p$unit_type == "edge") {
    measured <- edges[match(p$unit_ids, edges$edge_id), , drop = FALSE]
    .network_draw_edges(nodes, measured, p$directed, colors, 3)
    if (schematic)
      graphics::points(nodes$x, nodes$y, pch = 21, bg = "white", col = "#173e60")
  } else {
    at <- match(p$unit_ids, nodes$node_id)
    if (schematic) graphics::points(nodes$x, nodes$y, pch = 21, bg = "white", col = "#173e60")
    graphics::points(nodes$x[at], nodes$y[at], pch = 19, col = colors, cex = 1.8)
  }
  .network_draw_labels(nodes, node_labels, schematic)
  graphics::legend('topleft',legend=c(labels,'Missing'),col=c(legend_colors,'#999999'),
    pch=19,bty='n',cex=.7)
  invisible(p)
}

#' Plot time series for network nodes or edges
#'
#' Plots measurements from a panel against time. Each selected unit has its
#' own line, and missing observations leave gaps.
#'
#' @param x A bdynets_panel.
#' @param unit_ids The node or edge IDs to draw, in the desired order.
#' @param ... Additional base plot arguments, such as main and axes.
#' @param draw Draw the plot when TRUE.
#' @param xlab,ylab Axis labels.
#' @param ylim Optional y-axis limits.
#' @return Invisibly a table with time, unit_id and value for the selected series.
#' @export
network_trend <- function(x, unit_ids = x$unit_ids, ..., draw = TRUE,
    xlab = "Time", ylab = paste0(x$measure, " (", x$unit, ")"), ylim = NULL) {
  if (!inherits(x, "bdynets_panel")) stop("x must be a network panel", call. = FALSE)
  unit_ids <- .data_ids(unit_ids, "unit_ids")
  at <- match(unit_ids, x$unit_ids)
  if (anyNA(at)) stop("Unknown observation unit", call. = FALSE)
  values <- x$values[, at, drop = FALSE]
  if (isTRUE(draw)) {
    if (is.null(ylim)) ylim <- if (all(is.na(values))) c(0, 1) else range(values, na.rm = TRUE)
    colors <- grDevices::hcl.colors(length(unit_ids), "Dark 3")
    graphics::plot(x$time, values[, 1L], type = "n", xlab = xlab, ylab = ylab, ylim = ylim, ...)
    for (i in seq_along(unit_ids))
      graphics::lines(x$time, values[, i], type = "o", col = colors[i], lwd = 1.5, pch = 16, cex = .55)
    if (length(unit_ids) > 1L)
      graphics::legend("topleft", legend = unit_ids, col = colors, lty = 1, bty = "n")
  }
  invisible(data.frame(time = rep(x$time, length(unit_ids)),
    unit_id = rep(unit_ids, each = nrow(values)), value = as.vector(values)))
}
