prepare_ferries <- function() {

## ---- read-ferry
  counts <- read.csv("data/wsdot-quarterly-riders.csv", fileEncoding = "UTF-8")
  quarter <- paste("2026 Q", 1:3, sep = "")
  source <- jsonlite::read_json("data/raw/bts-washington-ferry-routes.geojson")
  crosswalk <- read.csv("data/segment-crosswalk.csv", fileEncoding = "UTF-8", colClasses = "character")

## ---- segments
  route <- lapply(source$features, `[[`, "properties")
  ids <- vapply(route, `[[`, "", "segment_id")
  index <- match(crosswalk$bts_segment_id, ids)
  fields <- c("seg_terminal1_id", "seg_terminal2_id")
  paths <- lapply(source$features[index], `[[`, "geometry")
  roads <- data.frame(road_id = crosswalk$segment,
    from = vapply(route[index], `[[`, "", fields[1]),
    to = vapply(route[index], `[[`, "", fields[2]))
  roads$geometry <- lapply(paths, function(x) do.call(rbind, lapply(x$coordinates, unlist)))

## ---- quarterly
  pairs <- subset(counts, segment %in% roads$road_id)
  values <- matrix(NA_real_, nrow = length(quarter), ncol = nrow(roads),
    dimnames = list(quarter, roads$road_id))
  values[cbind(match(pairs$quarter, quarter), match(pairs$segment, roads$road_id))] <- pairs$total_riders
  system <- subset(counts, segment == "System total")
  interisland <- subset(counts, segment == "InterIsland")
  nr <- match(quarter, system$quarter)
  ni <- match(quarter, interisland$quarter)
  coverage <- data.frame(quarter = quarter, mapped_total = rowSums(values),
    grouped_interisland = interisland$total_riders[ni], published_system_total = system$total_riders[nr])

## ---- ferry-input
  starts <- as.POSIXct(c("2026-01-01 00:00:00", "2026-04-01 00:00:00",
    "2026-07-01 00:00:00", "2026-10-01 00:00:00"), tz = "America/Los_Angeles")
  flow <- structure(list(input_type = "flow", unit = "reported riders/quarter",
    roads = roads, values = values, times = head(as.numeric(starts), -1L),
    interval_seconds = diff(as.numeric(starts)), clock = "absolute",
    timezone = "America/Los_Angeles", time_label_format = "%Y-%m-%d"),
    class = "trafficmap_data")

## ---- ferry-panel
  edges <- data.frame(edge_id = roads$road_id, from = roads$from, to = roads$to)
  terminal_ids <- unique(c(edges$from, edges$to))
  network <- bdynets::network_data(data.frame(node_id = terminal_ids), edges, directed = FALSE)
  trend <- bdynets::network_panel(values, 1:3, edges$edge_id, network, unit_type = "edge",
    measure = "Total riders", unit = "reported riders/quarter", aggregation = "Quarter totals")

## ---- result
  list(counts = counts, roads = roads, frames = bdynets::read_traffic(flow), coverage = coverage,
    panel = trend, terminal_count = length(terminal_ids))
}
