divvy_annual_data <- function(root) {
  zip <- file.path(root,"divvy-24-od-202511-202610-workdays.zip")
  read <- function(n,...) read.csv(unz(zip,n),...)
  edges <- read("edges.csv")
  calendar <- read("calendar-history.csv")
  fields <- c("timestamp",edges$Edge)
  pre <- read.csv(file.path(root,"october-lag-history.csv"))
  full <- rbind(pre[fields],calendar[fields])
  dates <- seq(as.Date("2025-10-25"),as.Date("2026-10-31"),by="day")
  expected <- paste(rep(dates,each=8),sprintf("%02d:00:00",rep(seq(0,21,3),length(dates))))
  stopifnot(identical(full$timestamp,expected))
  rows <- which(full$timestamp >= "2025-11" & as.integer(format(as.Date(full$timestamp),"%u"))<=5)
  counts <- as.matrix(full[edges$Edge])
  stopifnot(length(rows)==2080L,all(counts>=0),all(counts==floor(counts)),
            identical(full$timestamp[rows],read("counts.csv")$timestamp))
  list(times=full$timestamp[rows],edges=edges,Y=counts[rows,],groups=read("groups.csv"),
       X=do.call(cbind,lapply(divvy_lags,function(h) divvy_log_history(counts[rows-h,],seq_along(rows)))) ,
       A=as.matrix(read("A.csv",header=FALSE)))
}
