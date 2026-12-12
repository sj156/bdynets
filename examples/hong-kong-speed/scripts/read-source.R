hk_speed_dates <- c("2026-11-16", "2026-11-22")

hk_speed_sources <- function(base = ".") {
  file.path(base, "data", "raw", c("CENTERLINE.kmz",
    paste0("irnAvgSpeed-", hk_speed_dates, ".zip"), "source-manifest.csv"))
}

extract_hk_tables <- function(work, centerline, archives, script_dir = "scripts") {
  python <- Sys.which("python3")
  if (!nzchar(python)) stop("Python 3 is required to read the Hong Kong source archives.", call. = FALSE)
  script <- file.path(script_dir, "read-source.py")
  status <- system2(python, shQuote(c(script, work, centerline, archives)))
  if (status != 0L) stop("Could not read the Hong Kong source archives.", call. = FALSE)
}

read_hk_speed_tables <- function(work) {
  timezone <- "Asia/Hong_Kong"
  snapshots <- read.csv(file.path(work, "snapshots.csv"),
    colClasses = c(time = "character", irn_version = "character"))
  snapshots$source_time <- snapshots$time
  snapshots$time <- as.POSIXct(paste(snapshots$date, snapshots$source_time),
    format = "%Y-%m-%d %H:%M:%S", tz = timezone)
  if (anyNA(snapshots$time) || anyDuplicated(snapshots$time)) {
    stop("Expected distinct Hong Kong observation timestamps.", call. = FALSE)
  }
  observations <- read.csv(file.path(work, "observations.csv"),
    colClasses = c("integer", "character", "numeric", "character"))
  register <- read.csv(file.path(work, "register.csv"), colClasses = "character")
  vertices <- read.csv(file.path(work, "vertices.csv"),
    colClasses = c("character", "integer", "numeric", "numeric"))
  list(schema = "hong-kong-speed-source-v1", dates = hk_speed_dates, timezone = timezone,
    snapshots = snapshots, observations = observations,
    register = register, vertices = vertices)
}

read_hk_speed <- function(base = ".") {
  paths <- hk_speed_sources(base)
  work <- tempfile("hong-kong-source-")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  extract_hk_tables(work, paths[1L], paths[2:3], file.path(base, "scripts"))
  read_hk_speed_tables(work)
}
