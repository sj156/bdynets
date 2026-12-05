source(file.path(root,"design.R"))
archive <- file.path(root,"divvy-24-od-202511-202610-workdays.zip")
member <- function(n,...) read.csv(unz(archive,n),...)
cal <- member("calendar-history.csv")
ids <- member("edges.csv")$Edge
A <- as.matrix(member("A.csv",header=FALSE))
target <- which(cal$is_workday==1 & cal$timestamp>="2026-06" & cal$timestamp<"2026-09")
ts <- cal$timestamp[target]
origin <- target-8L
Yall <- as.matrix(cal[ids])
Y <- Yall[target,]
train_for <- function(i) which(target<=min(origin[i]))
val <- which(ts>="2026-07-16" & ts<"2026-08")
blocks <- lapply(1:3,function(b) which(ts>=divvy_refits[b] & ts<divvy_refits[b+1]))
stopifnot(all(lengths(blocks)==56),length(val)>0,
          all(as.numeric(difftime(as.POSIXct(ts,tz="UTC"),as.POSIXct(cal$timestamp[origin],tz="UTC"),units="hours"))==24))
