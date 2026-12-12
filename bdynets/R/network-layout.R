#' Prepare node positions for a network diagram
#'
#' Existing positions are used as supplied. With missing positions, only node
#' IDs and links determine the diagram layout. The result can be reused at
#' every time in an observation panel.
#'
#' @param x A bdynets_network or bdynets_panel.
#' @param method `"auto"` chooses Kamada–Kawai for graphs of up to 500 nodes
#'   with links and igraph available. A circle is used otherwise. Use `"kk"`
#'   to require igraph or `"circle"` to use node-ID order on a circle.
#' @return An object of the same class with node x/y coordinates.
#' @export
network_layout <- function(x, method = c("auto", "kk", "circle")) {
  method <- match.arg(method)
  if (inherits(x, "bdynets_panel")) {
    x$network <- network_layout(x$network, method)
    return(x)
  }
  if (!inherits(x, "bdynets_network")) stop("x must be a network or network panel", call. = FALSE)
  if (all(c("x", "y") %in% names(x$nodes))) return(x)

  ids <- sort(x$nodes$node_id, method = "radix")
  angle <- 2 * pi * (seq_along(ids) - 1L) / length(ids)
  xy <- cbind(cos(angle), sin(angle))
  if (method == "auto") {
    method <- if (length(ids) <= 500L && any(x$edges$from != x$edges$to) &&
                 requireNamespace("igraph", quietly = TRUE)) "kk" else "circle"
  }
  if (method == "kk") {
    if (!requireNamespace("igraph", quietly = TRUE))
      stop("The Kamada–Kawai layout requires the R package igraph", call. = FALSE)
    graph <- igraph::graph_from_data_frame(x$edges[c("from", "to")],
      directed = FALSE, vertices = data.frame(name = ids))
    graph <- igraph::simplify(graph)
    if (length(ids) > 2L && igraph::ecount(graph) > 0L)
      xy <- igraph::layout_with_kk(graph, coords = xy, weights = NA)
  }

  at <- match(x$nodes$node_id, ids)
  x$nodes$x <- xy[at, 1L]
  x$nodes$y <- xy[at, 2L]
  x["crs"] <- list(NULL)
  attr(x, "schematic_layout") <- method
  x
}
