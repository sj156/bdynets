prepare_barcelona <- function() {
## ---- journeys
  timezone <- "Europe/Madrid"
  nodes <- read.csv("data/zones.csv", colClasses = c(node_id = "character"))
  bounds <- c(1.92, 2.37, 41.25, 41.59)
  path <- "data/raw/Barcelona-Area-OD-2024-09-17.csv.gz"
  classes <- c("integer", "integer", "character", "character",
               rep("NULL", 9), "numeric", "NULL")
  records <- read.table(path, sep = "|", header = TRUE, quote = "",
    comment.char = "", colClasses = classes)
  date <- as.Date(as.character(unique(records$fecha)), "%Y%m%d")
  stopifnot(length(date) == 1L, !anyNA(date), !anyDuplicated(nodes$node_id),
    all(records$origen %in% nodes$node_id), all(records$destino %in% nodes$node_id),
    all(is.finite(records$viajes)), all(records$viajes >= 0))

## ---- aggregate
  hourly <- data.table::as.data.table(records)[,
    list(flow = sum(round(viajes * 1000)) / 1000),
    by = list(hour = periodo, origin_id = origen, destination_id = destino)]
  hourly <- as.data.frame(hourly)
  cross <- subset(hourly, origin_id != destination_id & flow > 0)
  totals <- tapply(cross$flow, factor(cross$hour, levels = 0:23), sum)
  peak <- function(h) h[which.max(totals[h + 1L])]
  hours <- c(peak(6:10), peak(16:20))
  clocks <- sprintf("%02d:00", hours)
  labels <- sprintf("%02d:00–%02d:00", hours, hours + 1L)

## ---- od-input
  top_n <- 100L
  ranked <- lapply(hours, function(h) {
    e <- cross[cross$hour == h, ]
    rank <- order(-e$flow, e$origin_id, e$destination_id, method = "radix")
    e[rank, c("origin_id", "destination_id", "flow")]
  })
  frames <- lapply(seq_along(hours), function(i) {
    h <- hours[i]
    s <- hourly[hourly$hour == h, ]
    routes <- head(ranked[[i]], top_n)
    routes$flow <- round(routes$flow)
    for (side in c("origin", "destination")) {
      key <- match(routes[[paste0(side, "_id")]], nodes$node_id)
      routes[[paste0(side, "_longitude")]] <- nodes$longitude[key]
      routes[[paste0(side, "_latitude")]] <- nodes$latitude[key]
    }
    start <- as.POSIXct(sprintf("%s %02d:00:00", date, h), tz = timezone)
    structure(list(routes = routes, nodes = nodes, all_nodes = nodes,
      selected_flow = round(sum(s$flow)), selected_records = sum(records$periodo == h),
      within_node_flow = round(sum(s$flow[s$origin_id == s$destination_id])),
      active_pairs = nrow(ranked[[i]]), start_time = start, end_time = start + 3600,
      timezone = timezone, unit = "estimated trips", status = "ok"),
      class = "bdynets_od_pairs")
  })

## ---- coverage
  city <- sprintf("08019%02d", 1:10)
  stopifnot(all(city %in% nodes$node_id))
  coverage <- do.call(rbind, lapply(seq_along(hours), function(i) {
    s <- ranked[[i]]
    shown <- head(s$flow, top_n)
    inside <- s$origin_id %in% city
    ends <- s$destination_id %in% city
    data.frame(Window = labels[i], Pairs = nrow(s), Trips = round(sum(s$flow)),
      Inbound = round(sum(s$flow[!inside & ends])),
      Outbound = round(sum(s$flow[inside & !ends])),
      Top100 = sprintf("%.2f%%", 100 * sum(shown) / sum(s$flow)))
  }))

## ---- matrix-data
  ids <- sprintf("D%02d", 1:10)
  od <- array(NA_real_, c(10, 10, 2), dimnames = list(ids, ids, labels))
  district <- subset(hourly, origin_id != destination_id)
  ix <- cbind(match(district$origin_id, city), match(district$destination_id, city),
              match(district$hour, hours))
  keep <- complete.cases(ix)
  od[ix[keep, , drop = FALSE]] <- district$flow[keep]

## ---- result
  list(nodes = nodes, hourly = hourly, frames = frames, coverage = coverage,
       matrix = od, bounds = bounds)
}
