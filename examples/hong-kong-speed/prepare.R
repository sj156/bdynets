if (sys.nframe() == 0L) {
  hk_script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(hk_script) != 1L) stop("Rscript entrypoint is required.")
  if (!file.exists(hk_script)) hk_script <- gsub("~+~", " ", hk_script, fixed = TRUE)
} else {
  hk_script <- tail(Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile)), 1L)[[1L]]
}
hk_base <- dirname(normalizePath(hk_script, mustWork = TRUE))
source(file.path(hk_base, "scripts", "read-source.R"), local = TRUE)

hk_corridors <- c("CROSS HARBOUR TUNNEL" = "Cross Harbour Tunnel",
  "EASTERN HARBOUR CROSSING" = "Eastern Harbour Crossing",
  "ISLAND EASTERN CORRIDOR" = "Island Eastern Corridor")

hk_hour_times <- function(native, hour = 0:23) {
  posix <- as.POSIXct(as.vector(t(outer(native$dates, sprintf("%02d:00", hour), paste))),
    format = "%Y-%m-%d %H:%M", tz = native$timezone)
  stopifnot(!anyNA(posix))
  posix
}

hk_speed_details <- function(native) {
  snapshots <- native$snapshots
  observations <- native$observations
  hours <- hk_hour_times(native)
  snapshot_hours <- floor(as.numeric(snapshots$time) / 3600) * 3600
  observed_hours <- match(snapshot_hours, as.numeric(hours))
  stopifnot(!anyNA(observed_hours))
  received <- tabulate(observed_hours, nbins = length(hours))

  obs <- data.table::as.data.table(observations)
  obs[, hour_id := observed_hours[match(snapshot_id, snapshots$snapshot_id)]]
  medians <- obs[valid == "Y",
    .(speed = stats::median(speed), valid_snapshots = .N),
    by = .(road_id = segment_id, hour_id)]

  register <- native$register
  grid <- data.table::CJ(road_id = register$ROUTE_ID, hour_id = seq_along(hours))
  hourly <- medians[grid, on = c("road_id", "hour_id")]
  hourly[, received_snapshots := received[hour_id]]
  hourly[is.na(valid_snapshots), valid_snapshots := 0L]
  hourly[valid_snapshots < ceiling(0.8 * received_snapshots), speed := NA_real_]
  morning_hours <- match(as.numeric(hk_hour_times(native, 8L)), as.numeric(hours))
  morning <- hourly[hour_id %in% morning_hours & !is.na(speed), .N, by = road_id]
  keep <- register$ROUTE_ID %in% morning$road_id[morning$N == length(morning_hours)]
  register <- register[keep, , drop = FALSE]

  region <- unname(hk_corridors[register$STREET_ENAME])
  region[is.na(region)] <- ""
  roads <- data.frame(road_id = register$ROUTE_ID, street_name = register$STREET_ENAME,
    travel_direction = register$TRAVEL_DIRECTION, region = region)
  vertices <- native$vertices[native$vertices$ROUTE_ID %in% roads$road_id, ]
  xy <- split(vertices, factor(vertices$ROUTE_ID, levels = roads$road_id))
  roads$geometry <- unname(lapply(xy, function(segment) {
    segment <- segment[order(segment$vertex), , drop = FALSE]
    as.matrix(segment[c("longitude", "latitude")])
  }))

  hourly <- hourly[road_id %in% roads$road_id]
  data.table::setorder(hourly, hour_id, road_id)
  observations <- as.data.frame(hourly)[c("road_id", "speed", "valid_snapshots", "received_snapshots")]
  observations$time <- hours[hourly$hour_id]
  observations <- observations[c("road_id", "time", "speed", "valid_snapshots", "received_snapshots")]
  definition <- "Median of valid source snapshots, with valid readings for at least 80% of received snapshots in the hour."
  input <- list(
    roads = roads, speed = observations, times = hours, interval_seconds = rep(3600, length(hours)),
    unit = "km/h", title = "Hong Kong road speed | Victoria Harbour",
    speed_label = "Hourly median speed", speed_definition = definition,
    timezone = native$timezone,
    provenance = list(
      source = "Hong Kong Transport Department Traffic Data of Strategic/Major Roads and Road Network",
      archive_dates = native$dates,
      road_key = "snapshot segment_id joins centerline ROUTE_ID",
      study_area = "Victoria Harbour, longitude 114.13–114.25 and latitude 22.275–22.34.",
      road_selection = "Roads satisfying the 08:00 valid snapshot requirement on both dates.",
      measurement = definition,
      corridors = unname(hk_corridors)
    )
  )
  list(input = input, received = received)
}

write_hk_speed <- function(native, input, output_dir, sources) {
  dictionary <- data.frame(
    table = c("roads", "roads", "roads", "speed", "speed"),
    field = c("street_name", "travel_direction", "region", "valid_snapshots", "received_snapshots"),
    meaning = c("Official centerline STREET_ENAME.", "Official centerline TRAVEL_DIRECTION code.",
      "Named analysis corridor, or blank for other matched roads.",
      "Distinct received snapshots carrying valid=Y for this road in the hour.",
      "Distinct official snapshots received in the hour; denominator for the valid coverage rule."))
  write_traffic_input(input, output_dir, source_files = sources, native = native,
    dictionary = dictionary)
}

prepare_example <- function(base = ".", output_dir = file.path(base, "prepared")) {
  native <- read_hk_speed(base)
  write_hk_speed(native, hk_speed_details(native)$input, output_dir, hk_speed_sources(base))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (length(args) != 1L) stop("Usage: Rscript prepare.R NEW_OUTPUT_DIRECTORY", call. = FALSE)
  source(file.path(hk_base, "scripts", "prepare-input.R"), local = TRUE)
  prepare_example(hk_base, args[[1L]])
}
rm(hk_script, hk_base)
