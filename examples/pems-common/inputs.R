# Resolve paths from the example directory, independent of the calling directory.
pems_raw_root <- function(base) file.path(base, "..", "..", "data", "raw", "pems")
pems_data_root <- function(base) file.path(base, "..", "..", "data", "demo", "pems")

pems_files <- function(raw_root, reference_root, metric) {
  manifest <- read.csv(file.path(raw_root, "source-manifest.csv"), stringsAsFactors = FALSE)
  stations <- c("detector04", "detector07", "detector08", "detector12",
                "metadata", "incidents", "details")
  references <- c("station_map", "flow_geometry", "annotations",
                  switch(metric, flow = "flow_manifest",
                         speed = c("speed_manifest", "speed_geometry", "legacy_geometry"),
                         stop("Unknown PeMS metric")))
  roles <- c(stations, references)
  if (anyDuplicated(manifest$role) || !all(roles %in% manifest$role))
    stop("Check the roles in the shared PeMS source manifest.")
  roots <- ifelse(roles %in% stations, raw_root, reference_root)
  setNames(file.path(roots, manifest$file[match(roles, manifest$role)]), roles)
}
