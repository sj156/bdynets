# Run from the repository root. All inputs are frozen in this checkout.
args <- commandArgs(TRUE)
if (length(args) != 1 || !dir.create(args[1], recursive = TRUE))
  stop("Supply a new output directory")
out <- function(name) file.path(args[1], name)
root <- "GLS-paper/applications/pems"
bay <- function(name) file.path(root, "bay-area", name)
zip <- file.path(root, "workstation", "pems-orange-county-workdays.zip")

draw <- function(region, layer, stations, paths, subtitle) {
  con <- gzfile(file.path("data/demo/pems", paste0(layer, ".geojson.gz")), "rb")
  on.exit(close(con))
  features <- jsonlite::fromJSON(con, simplifyVector = FALSE)$features
  pdf(out(paste0(region, ".pdf")), width = 9, height = 9)
  on.exit(dev.off(), add = TRUE)
  x <- stations$longitude
  y <- stations$latitude
  plot(x, y, type = "n", asp = 1 / cos(mean(y) * pi / 180),
       xlab = "Longitude", ylab = "Latitude", main = subtitle)
  for (f in features) {
    g <- f$geometry
    if (identical(g$type, "LineString")) {
      xy <- matrix(unlist(g$coordinates), ncol = 2, byrow = TRUE)
      lines(xy, col = "#DEE3E6", lwd = 0.5)
    }
  }
  for (path in paths) lines(path, col = "#007879", lwd = 1.4)
  points(x, y, pch = 16, cex = 0.55, col = "#8F3422")
  mtext("OpenFreeMap | © OpenMapTiles | © OpenStreetMap contributors (ODbL)",
        side = 1, line = 4, cex = 0.75)
}

# Keep station endpoints separate from the internal OSM vertices.
n <- read.csv(bay("nodes.csv"))
e <- read.csv(bay("edges.csv"))
p <- readRDS(bay("network225.rds"))
f <- jsonlite::fromJSON(bay("network225.geojson"))$features
paths <- f$geometry$coordinates
stopifnot(identical(n$section, p$unit_ids), identical(e$edge_id, f$properties$edge_id),
          identical(e$from, p$network$edges$from), identical(e$to, p$network$edges$to),
          all(e$from %in% n$section), all(e$to %in% n$section))
vertices <- do.call(rbind, lapply(seq_along(paths), function(i) {
  xy <- paths[[i]]
  ids <- strsplit(trimws(e$nodes[i]), "[[:space:]]+")[[1]]
  stopifnot(nrow(xy) == length(ids) + 2)
  data.frame(edge_id = e$edge_id[i], position = seq_len(nrow(xy)),
             vertex = c(e$from[i], paste0("osm:", ids), e$to[i]),
             longitude = xy[, 1], latitude = xy[, 2])
}))
write.csv(vertices, out("bay-area-vertices.csv"), row.names = FALSE)
write.csv(e[c("edge_id","from","to","metres","ways")], out("bay-area-links.csv"), row.names = FALSE)
draw("bay-area", "bay-area", n, paths, "Bay Area freeway links and stations")

n <- read.csv(unz(zip, "selected_segments_city.csv"))
e <- read.csv(unz(zip, "network_adjacency.csv"))
g <- readRDS(unzip(zip, files = "workday-input.rds", exdir = tempdir()))$graph
stopifnot(all(n$segment_id[e$source] == e$source_segment_id),
          all(n$segment_id[e$target] == e$target_segment_id))
A <- matrix(0, nrow(n), nrow(n))
A[cbind(e$target, e$source)] <- 1
stopifnot(identical(dim(A), dim(g$A)), all(A == g$A))
write.csv(n[c("segment_id","longitude","latitude","matched_osm_way","osm_node")],
          out("orange-county-stations.csv"), row.names = FALSE)
write.csv(e[c("source_segment_id","target_segment_id","distance_m","osm_way_path")],
          out("orange-county-links.csv"), row.names = FALSE)
v <- read.csv("data/demo/pems/orange-county.csv.gz")
key <- paste(e$source_segment_id, e$target_segment_id)
link <- match(paste(v$source, v$target), key)
stopifnot(!anyNA(link), !anyDuplicated(key), all(seq_along(key) %in% link))
paths <- lapply(seq_along(key), function(i) {
  rows <- v[link == i, ]
  stopifnot(nrow(rows) >= 2, all(rows$position == seq_len(nrow(rows))))
  xy <- as.matrix(rows[c("longitude", "latitude")])
  lat <- xy[, 2] * pi / 180
  dx <- diff(xy[, 1]) * cos((lat[-1] + lat[-length(lat)]) / 2)
  metres <- 111195 * sum(sqrt(dx^2 + diff(xy[, 2])^2))
  stopifnot(abs(metres - e$distance_m[i]) < 5)
  xy
})
write.csv(v, out("orange-county-vertices.csv"), row.names = FALSE)
draw("orange-county", "los-angeles", n, paths, "Orange County freeway links and stations")
