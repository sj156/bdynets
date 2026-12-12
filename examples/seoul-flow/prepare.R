if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(script) != 1L) stop("Rscript entrypoint is required.")
  if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
} else {
  script <- tail(Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile)), 1L)[[1L]]
}
case_dir <- dirname(normalizePath(script, mustWork = TRUE))

seoul_day <- "2026-09-16"
seoul_timezone <- "Asia/Seoul"
seoul_map_times <- c("08:00", "14:00", "18:00")
bridge_site <- "C-09"
bridge_regions <- c("Toward downtown", "Away from downtown")

seoul_sources <- function(base = ".") {
  manifest <- file.path(base, "data/raw/source-manifest.csv")
  c(manifest, file.path(base, "data/raw", utils::read.csv(manifest)$file))
}

run_seoul_reader <- function(script_dir, script, arguments) {
  path <- file.path(script_dir, script)
  status <- system2("python3", shQuote(c(path, arguments)))
  if (status != 0L) stop("Seoul source conversion failed in ", script, ".", call. = FALSE)
}

seoul_station_day <- function(workbook, derived, script_dir = "scripts") {
  station_file <- file.path(derived, "station-day.csv.gz")
  run_seoul_reader(script_dir, "read-workbook.py", c(workbook, station_file))
  utils::read.csv(station_file, check.names = FALSE, fileEncoding = "UTF-8")
}

seoul_matched_links <- function(raw, derived, script_dir = "scripts") {
  run_seoul_reader(script_dir, "match-sources.py", c(raw, derived))
  read_table <- function(name) {
    utils::read.csv(file.path(derived, name), check.names = FALSE,
      fileEncoding = "UTF-8", colClasses = c(link_id = "character"))
  }
  list(roads = read_table("road-matches.csv"), vertices = read_table("road-vertices.csv.gz"))
}

read_seoul <- function(base = ".") {
  raw <- file.path(base, "data", "raw")
  derived <- tempfile("seoul-source-")
  dir.create(derived)
  on.exit(unlink(derived, recursive = TRUE), add = TRUE)
  script_dir <- file.path(base, "scripts")
  stations <- seoul_station_day(file.path(raw, "seoul-topis-2026-09.xlsx"), derived, script_dir)
  links <- seoul_matched_links(raw, derived, script_dir)
  native <- c(list(stations = stations), links)
  stopifnot(nrow(stations) == 268L, length(unique(stations$site)) == 135L,
    nrow(native$roads) == 215L, !anyDuplicated(native$roads$link_id),
    !anyDuplicated(stations[c("site", "direction")]),
    sum(native$roads$also_within_15m) == 192L,
    setequal(native$roads$link_id, native$vertices$link_id))
  native
}

seoul_inputs <- function(native) {
  matches <- native$roads
  fields <- !startsWith(names(matches), "flow_")
  roads <- cbind(road_id = matches$link_id,
    region = ifelse(nzchar(matches$district), matches$district, "Unassigned"), matches[fields])
  groups <- split(native$vertices, factor(native$vertices$link_id, levels = roads$road_id))
  roads$geometry <- unname(lapply(groups, function(x) {
    x <- x[order(x$vertex), ]
    stopifnot(nrow(x) >= 2L, identical(x$vertex, seq_len(nrow(x))))
    as.matrix(x[c("longitude", "latitude")])
  }))

  days <- native$stations
  station_row <- match(paste(roads$site, roads$traffic_direction),
    paste(days$site, days$direction))
  stopifnot(!anyNA(station_row))
  clocks <- sprintf("%02d:00", 0:23)
  rates <- as.matrix(days[station_row, clocks])
  stopifnot(all(is.finite(rates) & rates >= 0))
  for (label in seoul_map_times) {
    field <- paste0("flow_", sub(":", "", label, fixed = TRUE))
    stopifnot(all(rates[, label] == matches[[field]]))
  }

  midnight <- as.POSIXct(paste(seoul_day, "00:00"), format = "%Y-%m-%d %H:%M",
    tz = seoul_timezone)
  times <- midnight + 3600 * seq_along(clocks) - 3600
  flow <- data.frame(road_id = rep(roads$road_id, each = length(times)),
    time = rep(times, nrow(roads)), flow = as.vector(t(rates)))
  map <- list(roads = roads, flow = flow, times = times, interval_seconds = rep(3600, 24L),
    timezone = seoul_timezone, time_label_format = "%Y-%m-%d %H:%M",
    unit = "vehicles/hour", title = "Seoul road flow",
    provenance = list(date = seoul_day, source = "Seoul TOPIS hourly counts and service-link geometry",
      source_sites = 139, complete_sites = 135, complete_station_directions = 268,
      common_road_ids = 215, also_retained_at_15_m = 192, primary_max_offset_m = 25,
      competing_same_name_margin_m = 4))

  bridge_roads <- roads[roads$site == bridge_site, ]
  stopifnot(nrow(bridge_roads) == 2L, setequal(bridge_roads$traffic_direction, c("유입", "유출")))
  bridge_roads$region <- bridge_regions[match(bridge_roads$traffic_direction, c("유입", "유출"))]
  bridge <- list(roads = bridge_roads, flow = flow[flow$road_id %in% bridge_roads$road_id, ],
    times = times, interval_seconds = rep(3600, 24L), unit = "vehicles/hour",
    title = "Hangang Bridge", timezone = seoul_timezone, time_label_format = "%H:%M",
    provenance = list(date = seoul_day, source = "Seoul TOPIS", station = bridge_site,
      measurement = "Published hourly vehicle counts for each direction"))
  list(map = map, bridge = bridge)
}

write_seoul <- function(native, inputs, output_dir, sources) {
  columns <- c("link_id", "site", "traffic_direction", "street", "district", "from_node",
    "to_node", "measured_direction", "match_method", "distance_m", "also_within_15m")
  dictionary <- data.frame(table = "roads", field = columns, meaning = c(
    "Official Seoul directional service link identifier.", "TOPIS count station identifier.",
    "TOPIS inbound or outbound direction code.", "Official service-link road name.",
    "District label in the road register, where present.", "Official link start node name.",
    "Official link end node name.", "TOPIS landmark-to-landmark direction label.",
    "Evidence used to assign the observed direction to the link.", "Distance from detector to line in metres.",
    "The same link ID is also eligible at a 15 metre distance limit."))
  result <- write_traffic_input(inputs$map, output_dir, source_files = sources,
    native = native, dictionary = dictionary)
  write_traffic_input(inputs$bridge, file.path(output_dir, "hangang-bridge"),
    source_files = sources, dictionary = dictionary)
  invisible(result)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (length(args) != 1L) stop("Usage: Rscript prepare.R NEW_OUTPUT_DIRECTORY", call. = FALSE)
  source(file.path(case_dir, "scripts", "prepare-input.R"), local = TRUE)
  native <- read_seoul(case_dir)
  write_seoul(native, seoul_inputs(native), args[[1L]], seoul_sources(case_dir))
}
rm(script, case_dir)
