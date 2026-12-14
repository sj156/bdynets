prepare_taipei <- function() {

## ---- journeys
  timezone <- "Asia/Taipei"
  source <- read.csv("data/raw/taipei-od-2025-09-01.csv.gz",
    fileEncoding = "UTF-8-BOM", colClasses = "character", check.names = FALSE)
  source_nodes <- read.csv("data/station-locations.csv",
    fileEncoding = "UTF-8", colClasses = c(node_id = "character"))

## ---- stations
  station_key <- function(x) {
    x <- gsub("台", "臺", trimws(x), fixed = TRUE)
    x[!endsWith(x, "車站")] <- sub("站+$", "", x[!endsWith(x, "車站")])
    x
  }
  records <- data.frame(origin_id = station_key(source[[3]]), destination_id = station_key(source[[4]]),
    flow = as.integer(source[[5]]), hour = as.integer(source[[2]]))
  matched <- records$origin_id %in% source_nodes$node_id & records$destination_id %in% source_nodes$node_id
  mapped <- records[matched, ]
  used <- unique(c(mapped$origin_id, mapped$destination_id))
  nodes <- source_nodes[source_nodes$node_id %in% used, c("node_id", "longitude", "latitude")]
  nodes$member_weight <- 1
  bounds <- c(121.385, 121.642, 24.940, 25.184)

## ---- od-input
  hours <- c(8L, 18L)
  windows <- as.POSIXct(sprintf("2025-09-01 %02d:00:00", hours), tz = timezone)
  frames <- lapply(seq_along(hours), function(i) {
    s <- mapped[mapped$hour == hours[i], ]
    edges <- s[s$origin_id != s$destination_id & s$flow > 0, c("origin_id", "destination_id", "flow")]
    sorted <- order(-edges$flow, edges$origin_id, edges$destination_id, method = "radix")
    routes <- head(edges[sorted, ], 20L)
    a <- match(routes$origin_id, nodes$node_id)
    b <- match(routes$destination_id, nodes$node_id)
    routes$origin_longitude <- nodes$longitude[a]
    routes$origin_latitude <- nodes$latitude[a]
    routes$destination_longitude <- nodes$longitude[b]
    routes$destination_latitude <- nodes$latitude[b]
    structure(list(routes = routes, nodes = nodes, all_nodes = nodes,
      selected_flow = sum(s$flow), selected_records = nrow(s),
      active_pairs = nrow(edges),
      within_node_flow = sum(s$flow[s$origin_id == s$destination_id]),
      start_time = windows[i], end_time = windows[i] + 3600, timezone = timezone,
      unit = "passenger journeys", status = "ok"), class = "bdynets_od_pairs")
  })

## ---- coverage
  cross_station <- records$origin_id != records$destination_id
  coverage <- do.call(rbind, lapply(seq_along(hours), function(i) {
    take <- records$hour == hours[i] & cross_station
    data.frame(window = sprintf("%02d:00–%02d:00", hours[i], hours[i] + 1L),
      source_journeys = sum(records$flow[take]),
      geocoded_journeys = sum(records$flow[take & matched]),
      positive_mapped_pairs = frames[[i]]$active_pairs,
      shown_journeys = sum(frames[[i]]$routes$flow))
  }))

## ---- matrix-data
  station_labels <- c("臺北車站" = "Taipei Main", "西門" = "Ximen", "BL板橋" = "Banqiao (BL)",
    "市政府" = "Taipei City Hall", "忠孝復興" = "Zhongxiao Fuxing", "中山" = "Zhongshan")
  ids <- names(station_labels)
  od <- array(NA_real_, c(length(ids), length(ids), length(hours)),
    dimnames = list(unname(station_labels), unname(station_labels),
      sprintf("%02d:00–%02d:00", hours, hours + 1L)))
  ix <- cbind(match(mapped$origin_id, ids), match(mapped$destination_id, ids),
    match(mapped$hour, hours))
  relevant <- complete.cases(ix)
  od[ix[relevant, , drop = FALSE]] <- mapped$flow[relevant]

## ---- result
  list(raw = source, nodes = nodes, frames = frames, hours = sprintf("%02d:00", hours),
    bounds = bounds, matrix = od, coverage = coverage,
    missing_hours = setdiff(0:23, unique(records$hour)))
}
