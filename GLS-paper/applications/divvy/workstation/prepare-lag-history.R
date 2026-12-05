# Rebuild the 56 pre-period slots from the original October 2025 Divvy ZIP.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
archive <- file.path(args[2],"divvy-24-od-202511-202610-workdays.zip")
groups <- read.csv(unz(archive,"groups.csv"))
edges <- read.csv(unz(archive,"edges.csv"))
tmp <- tempfile()
dir.create(tmp)
csv <- unzip(args[1],"202510-divvy-tripdata.csv",exdir=tmp)
trips <- data.table::fread(csv, colClasses=c(started_at="character"),data.table=FALSE)
unlink(tmp,recursive=TRUE)
trips <- subset(trips, started_at >= "2025-10-25" & started_at < "2025-11" &
  !is.na(ride_id) & nzchar(start_station_name) & nzchar(end_station_name) &
  !is.na(start_station_name) & !is.na(end_station_name) &
  is.finite(start_lat) & is.finite(start_lng) & is.finite(end_lat) & is.finite(end_lng))
trips <- trips[!duplicated(trips$ride_id),]
nearest <- function(lat,lon) {
  rad <- pi/180
  best <- rep(Inf,length(lat))
  node <- rep(NA_integer_,length(lat))
  for (j in seq_len(nrow(groups))) {
    a <- sin((lat-groups$latitude[j])*rad/2)^2 +
      cos(lat*rad)*cos(groups$latitude[j]*rad)*sin((lon-groups$longitude[j])*rad/2)^2
    dist <- 2*6371008.8*asin(sqrt(pmin(a,1)))
    use <- dist<best & dist<=1500
    node[use] <- groups$node_id[j]
    best[use] <- dist[use]
  }
  node
}
od <- match(paste(nearest(trips$start_lat,trips$start_lng),nearest(trips$end_lat,trips$end_lng)),
            paste(edges$origin_node_idx,edges$destination_node_idx))
slot <- 1L + 8L*as.integer(as.Date(substr(trips$started_at,1,10))-as.Date("2025-10-25")) +
  as.integer(substr(trips$started_at,12,13))%/%3L
counts <- matrix(tabulate(slot+56L*(od-1L),56L*24L),56L,dimnames=list(NULL,edges$Edge))
times <- seq(as.POSIXct("2025-10-25",tz="UTC"),by="3 hours",length.out=56)
write.csv(data.frame(timestamp=format(times,"%Y-%m-%d %H:%M:%S",tz="UTC"),counts),
          file.path(args[2],"october-lag-history.csv"),row.names=FALSE)
