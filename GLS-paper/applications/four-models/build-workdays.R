#!/usr/bin/env Rscript
# Rebuild the Divvy study inputs without modifying the manuscript data or any fit.
# Usage: Rscript --vanilla build-workdays.R NEW_OUTPUT [path/to/divvy/workstation]
root <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])))
args <- commandArgs(TRUE)
if(!length(args)%in%1:2)stop("Supply a new output directory, optionally followed by the workstation directory.")
out <- path.expand(args[1L])
if(file.exists(out))stop("Use a new directory for the rebuilt files.")
work <- normalizePath(if(length(args)==2L)args[2L] else file.path(root,"../divvy/workstation"),mustWork=TRUE)
sources <- c("divvy/workstation/divvy-24-od-202511-202610-workdays.zip"="e6a7a2ca6e88abde67fb2165bbd8a404",
             "divvy/workstation/october-lag-history.csv"="943a8007938f2aebc1c10b5607d35879")
paths <- file.path(work,basename(names(sources)))
stopifnot(identical(unname(tools::md5sum(paths)),unname(sources)))
read_archive <- function(name,...)read.csv(unz(paths[1L],name),...)
edges <- read_archive("edges.csv")
ids <- edges$Edge
A <- as.matrix(read_archive("A.csv",header=FALSE))
dimnames(A) <- list(ids,ids)
storage.mode(A) <- "double"
stopifnot(identical(ids,sprintf("e%02d",1:24)),sum(A)==82L,
          all(A==outer(edges$a,edges$b,"==")),all(diag(A)==0))
graph <- list(edges=data.frame(name=ids),A=A,W=A/pmax(1,rowSums(A)))

# Observed dates for the eleven recurring U.S. federal holidays on a
# Monday-Friday schedule (5 USC 6103). July 4, 2026 falls on Saturday.
holidays <- c("2025-11-11"="Veterans Day", "2025-11-27"="Thanksgiving Day",
              "2025-12-25"="Christmas Day", "2026-01-01"="New Year's Day",
              "2026-01-19"="Birthday of Martin Luther King Jr.",
              "2026-02-16"="Washington's Birthday", "2026-05-25"="Memorial Day",
              "2026-06-19"="Juneteenth National Independence Day",
              "2026-07-03"="Independence Day (observed)", "2026-09-07"="Labor Day",
              "2026-10-12"="Columbus Day")
dates <- seq(as.Date("2025-11-01"),as.Date("2026-10-31"),by="day")
weekday <- as.integer(format(dates,"%u"))<=5L
holiday <- as.character(dates)%in%names(holidays)
calendar <- data.frame(date=as.character(dates),is_weekday=as.integer(weekday),
  is_holiday=as.integer(holiday),is_workday=as.integer(weekday & !holiday),
  holiday=ifelse(holiday,unname(holidays[as.character(dates)]),""))
# The formal analysis uses the historical late-July selection window.
calendar$summer_role <- with(calendar, ifelse(is_workday==0L | date<"2026-06-01" | date>"2026-08-31","",
  ifelse(date<"2026-07-16","estimation",ifelse(date<"2026-08-01","validation","evaluation"))))
stopifnot(sum(weekday)==260L,sum(holiday)==11L,sum(calendar$is_workday)==249L,
          sum(calendar$summer_role=="estimation")==31L,
          sum(calendar$summer_role=="validation")==12L,
          sum(calendar$summer_role=="evaluation")==21L)

# The local clock is a grid of wall-clock labels. Use the original history
# before selecting outcomes, including the Sunday night before Monday.
old <- read_archive("counts.csv")
cal <- read_archive("calendar-history.csv")
cols <- c("timestamp",ids)
grid <- rbind(read.csv(paths[2L])[cols],cal[cols])
clock <- grid$timestamp
y <- as.matrix(grid[ids])
expected <- paste(rep(seq(as.Date("2025-10-25"),as.Date("2026-10-31"),by="day"),each=8L),
                  sprintf("%02d:00:00",seq(0L,21L,by=3L)))
where <- match(old$timestamp,clock)
stopifnot(identical(clock,expected),all(is.finite(y)),all(y==floor(y)),all(y>=0),
          identical(old$timestamp,cal$timestamp[rep(weekday,each=8L)]),
          all(as.matrix(old[ids])==y[where,]),sum(y[where,])==770335L)
closed <- substr(old$timestamp,1L,10L)%in%names(holidays)
clean <- old[!closed,cols]
clean$is_holiday <- 0L
clean$is_workday <- 1L
stopifnot(nrow(clean)==1992L,identical(substr(clean$timestamp,1L,10L),
          rep(calendar$date[calendar$is_workday==1L],each=8L)))
stopifnot(dir.create(out,recursive=TRUE))
write.csv(calendar,file.path(out,"divvy-calendar.csv"),row.names=FALSE)
write.csv(clean,file.path(out,"divvy-workdays.csv"),row.names=FALSE)
cat(nrow(clean)/8,"workdays,",sum(as.matrix(clean[ids])),"departures.\n")

lags <- c(1L,2L,3L,4L,8L,56L)
ij <- which(A>0 | diag(24L)==1,arr.ind=TRUE)
pairs <- do.call(rbind,lapply(lags,function(h)data.frame(target=as.integer(ij[,1]),
                 source=as.integer(ij[,2]),lag=h,affinity=1)))
pairs <- pairs[order(pairs$target,pairs$lag,pairs$source),]
rownames(pairs) <- NULL
pairs$pair_id <- seq_len(nrow(pairs))
pairs$pair <- paste0(ids[pairs$source]," -> ",ids[pairs$target]," [lag ",pairs$lag,"]")
stopifnot(nrow(pairs)==636L)

# Only divvy is launchable. The other cleaned panels are for archive checks.
windows <- list(winter=c("2025-12","2026-02"),may=c("2026-03","2026-05"),
                divvy=c("2026-06","2026-08"),sep=c("2026-07","2026-09"))
month <- substr(clock,1L,7L)
for(key in names(windows)){
  limits <- windows[[key]]
  i <- which(clock%in%clean$timestamp & month>=limits[1] & month<=limits[2])
  time <- clock[i]
  tr <- which(month[i]<limits[2])
  te <- which(month[i]==limits[2])
  Y <- y[i,,drop=FALSE]
  Q <- model.matrix(~factor(substr(time,12,13))+factor(format(as.Date(time),"%u")))[,-1,drop=FALSE]
  lag_counts <- setNames(lapply(lags,function(h)y[i-h,,drop=FALSE]),as.character(lags))
  quality <- matrix(TRUE,nrow(Y),ncol(Y))
  # Recompute this reference from earlier eligible workdays in this panel.
  # A removed holiday may still provide an exact physical lag.
  seasonal <- t(vapply(te,function(t){
    previous <- t-8L*(1:5)
    stopifnot(all(previous>0),all(substr(time[previous],12,13)==substr(time[t],12,13)))
    colMeans(Y[previous,,drop=FALSE])
  },numeric(24)))
  colnames(seasonal) <- ids
  d <- list(name=key,revision="cbbbedeec3685978957ef5f85998e2b8e81809ff",
            Y=Y,graph=graph,Q=Q,tr=tr,te=te,pre=lag_counts[["1"]][1,,drop=FALSE],
            time=time,seasonal=seasonal,mask=quality[te,,drop=FALSE],sources=sources,
            pairs=pairs,lag_counts=lag_counts,history=NULL,app="divvy",quality=quality,
            calendar_policy="US recurring federal holidays, observed Mon-Fri, 2025-11 to 2026-10")
  if(key=="divvy"){
    role <- calendar$summer_role[match(substr(time,1L,10L),calendar$date)]
    d$validation <- which(role=="validation")
    stopifnot(identical(tr,c(which(role=="estimation"),d$validation)),
              identical(te,which(role=="evaluation")))
  }
  saveRDS(d,file.path(out,paste0(key,".rds")),version=3L)
  cat(key,"train",length(tr),"test",length(te),"valid",sum(d$mask),"\n")
}
