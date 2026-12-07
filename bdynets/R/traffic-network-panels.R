#' Plot flow traces or fitted and forecast counts around a network map
#'
#' @param map A ggplot or grid grob showing observed network aggregates.
#'   The caller controls the aggregation period, map legend and highlighted edges.
#' @param left,right Data frames with one row per panel ID and time.
#'   Supply `id`, `time`, and `value`. IDs may denote edges or nodes. First
#'   appearance determines row order independently on each side. Flow panels
#'   may include a second series in `reference`. Count panels also require
#'   `observed`, `outer_lower`, and `outer_upper`; optional `lower` and
#'   `upper` describe uncertainty in the latent mean.
#' @param labels,colours Optional named vectors keyed by the original IDs.
#' @param side_titles Optional pair of column headings.
#' @param time_scale Optional ggplot x scale. To align different weeks use the
#'   same within-week coordinates on both sides and label the dates in the headings.
#' @param family Font family.
#' @param attribution Optional map credit.
#' @param reference_labels Labels for the main and comparison flow lines.
#' @param coverage_colours Colours for inside and outside the inclusive count interval.
#' @return A grid grob suitable for grid.draw or ggsave. Flow panels use their
#'   own vertical ranges. Count panels share a vertical range within each row.
#' @examples
#' x <- data.frame(id = "north", time = 1:4, value = c(3, 7, 4, 6),
#'                 reference = c(5, 2, 3, 2))
#' traffic_observed_panels(grid::rectGrob(), x, transform(x, id = "south"))
#' y <- transform(x[c("id","time","value")], observed = c(4, 8, 6, 3),
#'                outer_lower = 1, outer_upper = 7)
#' traffic_predictive_panels(grid::rectGrob(), y, y, side_titles = c("Fit","Forecast"))
#' @export
traffic_observed_panels <- function(map, left, right, labels = NULL, colours = NULL,
    side_titles = NULL, time_scale = NULL, family = "", attribution = NULL,
    reference_labels = c("As titled", "Reverse")) {
  paired <- "reference" %in% names(left)
  if (paired != ("reference" %in% names(right))) stop("Use reference on both sides")
  network_panel_pair(map, left, right, labels, colours, side_titles, time_scale,
    family, attribution, if (paired) reference_labels, NULL)
}
#' @rdname traffic_observed_panels
#' @export
traffic_predictive_panels <- function(map, left, right, labels = NULL, colours = NULL,
    side_titles = NULL, time_scale = NULL, family = "", attribution = NULL,
    coverage_colours = c("#007B49", "#CB242B")) {
  if (length(coverage_colours) != 2L) stop("Supply two coverage colours")
  network_panel_pair(map, left, right, labels, colours, side_titles, time_scale,
    family, attribution, c("Covered", "Uncovered"), coverage_colours)
}

network_panel_pair <- function(map, left, right, labels, colours, side_titles,
    time_scale, family, attribution, key_labels, coverage_colours) {
  ids <- lapply(list(left, right), function(d) unique(as.character(d$id)))
  all_ids <- unique(unlist(ids))
  if (is.null(colours)) colours <- stats::setNames(grDevices::hcl.colors(length(all_ids), "Dark 3"), all_ids)
  if (is.null(labels)) labels <- stats::setNames(all_ids, all_ids)
  left$id <- paste0("left/", left$id)
  right$id <- paste0("right/", right$id)
  keys <- unique(c(left$id, right$id))
  original <- unlist(ids)
  key <- NULL
  if (!is.null(key_labels)) {
    if (length(key_labels) != 2L) stop("Supply two legend labels")
    marks <- if (is.null(coverage_colours)) grid::segmentsGrob(
      c(.015,.49), .5, c(.09,.565), .5, gp=grid::gpar(
        col=c(unname(colours[original[1L]]),"#242424"), lty=c(1,2))) else
      grid::pointsGrob(c(.05,.525), c(.5,.5), pch=16, size=grid::unit(1.4,"mm"),
        gp=grid::gpar(col=coverage_colours))
    key <- grid::grobTree(marks, grid::textGrob(key_labels, x=c(.11,.59),
      hjust=0, gp=grid::gpar(fontfamily=family, fontsize=7)))
  }
  traffic_map_series(map, rbind(left,right), left=unique(left$id), right=unique(right$id),
    labels=stats::setNames(unname(labels[original]),keys),
    colours=stats::setNames(unname(colours[original]),keys),
    shared_y=if (is.null(coverage_colours)) FALSE else "row", map_width=1.43/3.43,
    side_titles=side_titles, time_scale=time_scale, panel_key=key, family=family,
    attribution=attribution, coverage_colours=coverage_colours, compact_axes=TRUE)
}
