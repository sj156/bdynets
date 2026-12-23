# Run from the repository root.
here <- "GLS-paper/applications/pems"
source(file.path(here,"data.R"))
source(file.path(here,"clean.R"))
full <- pems_data(file.path(here,"workstation/pems-orange-county-workdays.zip"),
                  pems_profile("full"))
d <- pems_clean(full)
x <- full$workday
id <- which(colSums(!x$quality_mask)==0)
z <- d$zero_runs
stopifnot(length(id)==165L, identical(which(d$audit$retained),id),
          all(d$workday$Y==x$Y_raw[,id]),sum(d$workday$Y==0)==94,
          sum(z$intervals[z$period=="June raw"])==sum(x$Y_raw==0),
          sum(z$intervals[z$period=="May working lag"])==sum(x$lag480_counts[1:480,]==0),
          all(is.na(z$valid_intervals[z$period=="May working lag"])),
          abs(mean(d$history$recent[x$split$train,]))<1e-10,
          identical(d$workday$graph$A,x$graph$A[id,id]),
          all(d$workday$pairs$source %in% seq_along(id)),
          all(d$workday$pairs$target %in% seq_along(id)))
for (key in c("workday","benchmark"))
  for (field in grep("^lag.*counts$",names(full[[key]]),value=TRUE))
    stopifnot(identical(d[[key]][[field]],full[[key]][[field]][,id]))
# No run may bridge the jump from Friday to Monday.
gap <- pems_zero_runs(matrix(0,2,1),c("2026-06-12 23:45:00","2026-06-15 00:00:00"),
                      "test","test",matrix(TRUE,2,1))
stopifnot(nrow(gap)==2L)
message("Detector selection, zero retention, graph and lags verified.")
