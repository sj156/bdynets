regional_place_labels <- function(features, extent, nodes) {
  places <- Filter(function(feature) feature$geometry$type == "Point", features)
  locations <- t(vapply(places, function(feature) unlist(feature$geometry$coordinates), numeric(2)))
  west <- extent[1]; east <- extent[2]
  south <- extent[3]; north <- extent[4]
  x <- (locations[, 1] - west) / (east - west)
  y <- (locations[, 2] - south) / (north - south)
  near_endpoint <- abs(outer(locations[, 1], nodes$x, "-")) < 0.08 * (east - west) &
                   abs(outer(locations[, 2], nodes$y, "-")) < 0.05 * (north - south)
  eligible <- which(x >= 0 & x < 1 & y >= 0 & y < 1 & rowSums(near_endpoint) == 0L)
  # One city label per cell, preferring the higher-priority source labels.
  cell <- paste(floor(5 * x[eligible]), floor(3 * y[eligible]))
  places[eligible[!duplicated(cell)]]
}

draw_geographic_map <- function(panel, pairs, extent, basemap, boundary_lines,
                                heading, subtitle, source, breaks, labels, legend_title) {
  nodes <- panel$network$nodes
  map_labels <- lapply(seq_len(nrow(nodes)), function(i) {
    list(type = "Feature",
         geometry = list(type = "Point", coordinates = c(nodes$x[i], nodes$y[i])),
         properties = list(label = nodes$label[i]))
  })
  place_labels <- regional_place_labels(basemap$features, extent, nodes)
  geography <- Filter(function(feature) feature$geometry$type != "Point", basemap$features)
  basemap$features <- c(boundary_lines, geography, map_labels, place_labels)
  palette <- c("#80afb7", "#4e90a5", "#286b8d", "#173b69")
  bdynets::traffic_map_canvas(extent, basemap, margins = c(4.5, 1.2, 5.1, 1.2))
  style <- bdynets::traffic_od_layer(pairs,
    flow_style = list(breaks = breaks, labels = labels, palette = palette,
                      curvature = 0.085, arrow_length = 0.19, single_flow_dashed = FALSE),
    legend = FALSE)
  graphics::legend("bottomleft", title = legend_title, legend = labels, col = palette,
                   lwd = 2.5, bty = "o", bg = "white", box.col = "#dbe2e7",
                   cex = 0.79, inset = 0.025)
  bdynets::traffic_map_caption(heading, subtitle, source)
  graphics::mtext(basemap$attribution, side = 1, line = 3.15, cex = 0.55, col = "#657278")
  invisible(list(pairs = pairs, extent = extent, style = style))
}

write_figure <- function(path, draw, ...) {
  bdynets::traffic_map_output(function() draw(...), output_file = path,
                             width = 10, height = 6.9, dpi = 170, draw = FALSE)
}
