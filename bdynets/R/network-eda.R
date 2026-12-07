#' Prepare projected road paths for plotting flow or speed over time
#' @param x Prepared trafficmap_data object or its RDS path.
#' @return A list containing projected road paths, frame labels, measurements
#'   and a common range for all frames.
#' @export
prepare_road_view <- function(x) {
  road <- .tm_road_display(read_traffic(x))
  .prepare_path_view(road$roads$geometry, road$values, road$time_labels, road$unit)
}

.prepare_path_view <- function(geometry, values, labels, unit) {
  if (!length(geometry)) stop("No road geometry to plot")
  center <- .tm_longitude_center(unlist(lapply(geometry, function(g) g[, 1])))
  paths <- do.call(rbind, lapply(seq_along(geometry), function(i) {
    xy <- .tm_project(geometry[[i]], center)
    data.frame(road = i, x = xy[, 1], y = xy[, 2])
  }))
  finite <- values[is.finite(values)]
  limits <- if (length(finite)) range(finite) else c(0, 1)
  list(paths = paths, values = values, labels = labels,
       unit = unit, limits = limits)
}

#' Plot road flow or speed at one time point
#' @param view Result of prepare_road_view().
#' @param index One-based frame number.
#' @return A ggplot with a series-wide continuous colour scale.
#' @export
plot_road_frame <- function(view, index = 1L) {
  stopifnot(length(index) == 1L, index %in% seq_len(nrow(view$values)))
  paths <- view$paths
  paths$value <- view$values[index, paths$road]
  ggplot2::ggplot(paths, ggplot2::aes(x, y, group = road, colour = value)) +
    ggplot2::geom_path() + ggplot2::coord_equal() +
    ggplot2::scale_colour_viridis_c(limits = view$limits, na.value = "grey75") +
    ggplot2::labs(title = view$labels[index], colour = view$unit) +
    ggplot2::theme_void()
}

#' Plot an origin-destination heatmap for one time window
#' @param counts Numeric origin by destination by time array with origin and
#'   destination dimnames. Use zero for observed zero and NA for missing.
#' @param index One-based time index.
#' @return A ggplot heatmap with fixed station order and series-wide limits.
#' @export
plot_od_matrix <- function(counts, index = 1L) {
  dims <- dim(counts)
  ids <- dimnames(counts)
  stopifnot(is.numeric(counts), length(dims) == 3L, all(dims > 0),
            length(index) == 1L, index %in% seq_len(dims[3]),
            !is.null(ids[[1]]), !is.null(ids[[2]]),
            !anyDuplicated(ids[[1]]), !anyDuplicated(ids[[2]]),
            all(is.na(counts) | (is.finite(counts) & counts >= 0)))
  cells <- expand.grid(origin = factor(ids[[1]], levels = rev(ids[[1]])),
                       destination = factor(ids[[2]], levels = ids[[2]]))
  cells$count <- as.vector(counts[, , index])
  title <- if (is.null(ids[[3]])) paste("Frame", index) else ids[[3]][index]
  ggplot2::ggplot(cells, ggplot2::aes(destination, origin, fill = count)) +
    ggplot2::geom_tile() + ggplot2::coord_equal() +
    ggplot2::scale_fill_viridis_c(limits = c(0, max(0, counts, na.rm = TRUE)),
                                  na.value = "grey75") +
    ggplot2::labs(title = title, fill = "Trips")
}

#' Save each plot to a separate PNG file
#' @param plots List of ggplot objects in frame order.
#' @param files New PNG paths, one per plot, in existing directories.
#' @param workers Positive integer number of local worker processes.
#' @param width,height Figure dimensions in inches.
#' @param dpi Resolution in dots per inch.
#' @return Invisibly, the output paths in input order.
#' @export
save_network_plots <- function(plots, files, workers = 1L, width = 8, height = 6, dpi = 150) {
  stopifnot(is.list(plots), length(plots) > 0, length(files) == length(plots),
            all(vapply(plots, inherits, logical(1), "ggplot")),
            all(tolower(tools::file_ext(files)) == "png"),
            all(dir.exists(dirname(files))), !any(file.exists(files)),
            length(workers) == 1L, is.finite(workers), workers >= 1,
            workers == floor(workers))
  paths <- file.path(normalizePath(dirname(files)), basename(files))
  stopifnot(!anyDuplicated(paths))
  jobs <- Map(list, plots, paths)
  workers <- min(workers, length(jobs))
  if (workers == 1L) {
    lapply(jobs, .save_network_png, width, height, dpi)
  } else {
    cluster <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cluster))
    parallel::parLapply(cluster, jobs, .save_network_png, width, height, dpi)
  }
  invisible(files)
}

.save_network_png <- function(job, width, height, dpi) {
  tmp <- tempfile(tmpdir = dirname(job[[2]]), fileext = ".png")
  on.exit(unlink(tmp))
  ggplot2::ggsave(tmp, job[[1]], width = width, height = height, dpi = dpi)
  if (!file.link(tmp, job[[2]])) stop("Could not publish ", job[[2]])
  NULL
}

#' Plot mean road measurements, observation coverage, or event counts over time
#' @param trend Data frame returned by traffic_trend().
#' @param metric Column to display.
#' @return A ggplot time-series line.
#' @export
plot_traffic_trend <- function(trend, metric = c("mean", "available", "events")) {
  metric <- match.arg(metric)
  stopifnot(inherits(trend, "traffic_trend"))
  data <- data.frame(time = trend$time, value = trend[[metric]])
  ggplot2::ggplot(data, ggplot2::aes(time, value)) + ggplot2::geom_line() +
    ggplot2::labs(x = "Time", y = if (metric == "mean") attr(trend, "unit") else metric)
}

#' Plot geographic origin-destination routes for each time window
#' @param frames Prepared bdynets_od_pairs frame or list of frames.
#' @return One ggplot per input window, returned in a list even for a single window.
#'   All plots share the station extent and trip colour scale.
#'   Arrows indicate direction. Rings mark routes with coincident endpoints.
#' @export
plot_od_routes <- function(frames) {
  if (inherits(frames, "bdynets_od_pairs")) frames <- list(frames)
  stopifnot(length(frames) > 0, all(vapply(frames, inherits, logical(1), "bdynets_od_pairs")))
  stations <- unique(do.call(rbind, lapply(frames, function(f) f$all_nodes[c("longitude", "latitude")])))
  if (!nrow(stations)) stop("Station coordinates are required")
  center <- .tm_longitude_center(stations$longitude)
  project <- function(data) .tm_project(as.matrix(data), center)
  coords <- project(stations)
  routes <- lapply(frames, function(f) .tm_od_drawable_routes(f$routes))
  max_flow <- max(0, unlist(lapply(routes, function(r) r$flow)))
  lapply(seq_along(frames), function(i) {
    r <- routes[[i]]
    a <- project(r[c("origin_longitude", "origin_latitude")])
    b <- project(r[c("destination_longitude", "destination_latitude")])
    d <- data.frame(x = a[,1], y = a[,2], xend = b[,1], yend = b[,2], flow = r$flow)
    same <- d$x == d$xend & d$y == d$yend
    nodes <- project(frames[[i]]$nodes[c("longitude", "latitude")])
    p <- ggplot2::ggplot() +
      ggplot2::geom_point(data = data.frame(x = nodes[,1], y = nodes[,2]), ggplot2::aes(x, y))
    if (any(!same)) p <- p + ggplot2::geom_curve(data = d[!same, ],
      ggplot2::aes(x, y, xend = xend, yend = yend, colour = flow),
      curvature = 0.12, arrow = grid::arrow(length = grid::unit(2, "mm")))
    if (any(same)) p <- p + ggplot2::geom_point(data = d[same, ],
      ggplot2::aes(x, y, colour = flow), shape = 1, size = 4)
    p + ggplot2::scale_colour_viridis_c(limits = c(0, max_flow)) +
      ggplot2::coord_equal(xlim = range(coords[,1]), ylim = range(coords[,2])) +
      ggplot2::labs(title = paste("OD window", i), colour = "Trips") + ggplot2::theme_void()
  })
}

#' @rdname prepare_road_view
#' @export
road_plot_data <- prepare_road_view

#' @rdname plot_road_frame
#' @export
road_frame_plot <- plot_road_frame

#' @rdname plot_od_matrix
#' @export
od_matrix_plot <- plot_od_matrix

#' @rdname plot_od_routes
#' @export
od_route_plots <- plot_od_routes

#' @rdname plot_traffic_trend
#' @export
traffic_trend_plot <- plot_traffic_trend
