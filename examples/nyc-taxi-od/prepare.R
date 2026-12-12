nyc_raw_file <- function(base, file) {
  file.path(base, "data", "raw", file)
}

read_nyc_source <- function(base, script, files, col_classes) {
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(csv))
  script <- file.path(base, "scripts", script)
  status <- system2("python3", shQuote(c(script, nyc_raw_file(base, files))), stdout = csv)
  if (status != 0L) stop("Could not read ", paste(files, collapse = ", "), call. = FALSE)
  read.csv(csv, colClasses = col_classes)
}

read_nyc_trips <- function(base = ".") {
  read_nyc_source(base, "read-trips.py", "yellow_tripdata_2026-01.parquet", "character")
}

read_nyc_nodes <- function(base = ".") {
  read_nyc_source(base, "prepare-zones.py", c("taxi_zones.zip", "taxi_zone_lookup.csv"),
    c(node_id = "character"))
}

prepare_nyc_day <- function(trips, nodes) {
  day <- "2026-01-14"
  timezone <- "America/New_York"
  airport_ids <- c("132", "138")
  midtown_ids <- c("161", "162", "164", "230")
  stopifnot(setequal(nodes$node_id, c(airport_ids, midtown_ids)),
    !anyDuplicated(nodes$node_id), all(is.finite(nodes$longitude)),
    all(is.finite(nodes$latitude)))
  pickup <- as.POSIXct(trips$tpep_pickup_datetime, format = "%Y-%m-%d %H:%M:%OS", tz = timezone)
  if (anyNA(pickup) || any(format(pickup, "%Y-%m-%d", tz = timezone) != day)) {
    stop("The day sample must contain valid pickup times on ", day, ".", call. = FALSE)
  }
  from_airport <- trips$PULocationID %in% airport_ids & trips$DOLocationID %in% midtown_ids
  to_airport <- trips$PULocationID %in% midtown_ids & trips$DOLocationID %in% airport_ids
  keep <- which(from_airport | to_airport)
  flows <- data.frame(source_row = keep, time = pickup[keep],
    origin_id = trips$PULocationID[keep], destination_id = trips$DOLocationID[keep],
    flow = rep.int(1L, length(keep)))
  provenance <- list(source = "NYC TLC Yellow Taxi Trip Records, January 2026",
    pickup_date = day, timezone = timezone, source_departures = nrow(trips),
    retained_trips = nrow(flows), airport_ids = airport_ids, midtown_ids = midtown_ids)
  input <- list(nodes = nodes, flows = flows, unit = "trips", time_kind = "instant",
    timezone = timezone, crs = "EPSG:4326", provenance = provenance)
  list(input = input, trips = trips, pickup = pickup)
}

write_nyc_zone_input <- function(input, output_dir, base = ".") {
  sources <- nyc_raw_file(base, c("yellow_tripdata_2026-01.parquet", "taxi_zones.zip",
    "taxi_zone_lookup.csv"))
  dictionary <- data.frame(table = c("flows", "nodes", "nodes"),
    field = c("source_row", "zone", "short_name"),
    meaning = c("One-based data-row position in the supplied Parquet.",
      "Official NYC TLC Taxi Zone name.", "Short display name for the zone."))
  write_traffic_input(input, output_dir, source_files = sources, dictionary = dictionary)
}

nyc_od_windows <- function(day, timezone) {
  local_time <- function(value) {
    as.POSIXct(paste(day, value), format = "%Y-%m-%d %H:%M", tz = timezone)
  }
  data.frame(window = c("Morning", "Evening"),
    start_time = local_time(c("07:00", "16:00")),
    end_time = local_time(c("10:00", "19:00")))
}

prepare_nyc_od <- function(day, zone_input) {
  provenance <- zone_input$provenance
  nodes <- zone_input$nodes
  windows <- nyc_od_windows(provenance$pickup_date, zone_input$timezone)
  frames <- selected <- vector("list", nrow(windows))
  for (i in seq_len(nrow(windows))) {
    window <- windows[i, ]
    selection <- traffic_od_select(zone_input,
      start_time = window$start_time, end_time = window$end_time)
    frames[[i]] <- traffic_od_pairs(selection)
    within_window <- zone_input$flows$time >= window$start_time &
      zone_input$flows$time < window$end_time
    rows <- zone_input$flows$source_row[within_window]
    stopifnot(length(rows) == selection$records)
    selected[[i]] <- data.frame(window = window$window, source_row = rows,
      day$trips[rows, , drop = FALSE], row.names = NULL)

    windows$source_records[i] <- sum(day$pickup >= window$start_time & day$pickup < window$end_time)
    windows$selected_trips[i] <- selection$records
    windows$directed_pairs[i] <- frames[[i]]$active_pairs
  }
  routes <- do.call(rbind, Map(function(window, frame) data.frame(window, frame$routes),
    windows$window, frames))
  routes$origin_zone <- nodes$zone[match(routes$origin_id, nodes$node_id)]
  routes$destination_zone <- nodes$zone[match(routes$destination_id, nodes$node_id)]

  airport_ids <- provenance$airport_ids
  arrives <- routes$destination_id %in% airport_ids
  airport <- ifelse(arrives, routes$destination_id, routes$origin_id)
  direction <- ifelse(arrives, "To airport", "From airport")
  grouped <- aggregate(list(trips = routes$flow),
    list(window = routes$window, airport = nodes$short_name[match(airport, nodes$node_id)],
      direction = direction), sum)
  directions <- merge(expand.grid(window = windows$window,
    airport = nodes$short_name[match(airport_ids, nodes$node_id)],
    direction = c("To airport", "From airport"), stringsAsFactors = FALSE),
    grouped, all.x = TRUE, sort = FALSE)
  directions$trips[is.na(directions$trips)] <- 0L

  list(day_records = provenance$source_departures, windows = windows, nodes = nodes,
    selected_trips = do.call(rbind, selected), routes = routes, directions = directions,
    frames = frames, provenance = provenance)
}

write_nyc_exports <- function(x, output_dir) {
  summary_file <- file.path(output_dir, "input.rds")
  frames_file <- file.path(output_dir, "od-frames.rds")
  saveRDS(x, summary_file, compress = "xz")
  saveRDS(x$frames, frames_file, compress = "xz")
  for (table in c("nodes", "routes", "directions", "selected_trips", "windows")) {
    write.csv(x[[table]], file.path(output_dir, paste0(table, ".csv")), row.names = FALSE)
  }
  invisible(c(summary = summary_file, frames = frames_file))
}

if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
  base <- dirname(normalizePath(script, mustWork = TRUE))
  args <- commandArgs(TRUE)
  if (length(args) != 1L) stop("Usage: Rscript prepare.R NEW_OUTPUT_DIRECTORY", call. = FALSE)
  output_dir <- args[[1L]]
  if (file.exists(output_dir)) stop("Choose a new preparation directory: ", output_dir, call. = FALSE)
  source(file.path(base, "scripts", "prepare-input.R"))
  day <- prepare_nyc_day(read_nyc_trips(base), read_nyc_nodes(base))
  zone_file <- write_nyc_zone_input(day$input, file.path(output_dir, "zones"), base)
  write_nyc_exports(prepare_nyc_od(day, readRDS(zone_file)), output_dir)
}
