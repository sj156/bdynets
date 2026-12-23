# Rscript --vanilla input/prepare.R path/to/Divvy/raw_data
suppressPackageStartupMessages(library(data.table))
setDTthreads(3L)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1L])
out <- dirname(normalizePath(script, mustWork = TRUE))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L) stop("Supply the directory containing May to July 2026 trip CSVs.")
raw_dir <- args[1L]
sources <- file.path(path.expand(raw_dir),sprintf("2026%02d-divvy-tripdata.csv",5:7))
stopifnot(all(file.exists(sources)))

# Use local departure dates, including records passed into the next file.
trips <- rbindlist(lapply(sources, function(path) {
  z <- fread(path, select = c("ride_id","started_at","start_station_name",
             "start_station_id","start_lat","start_lng"),
             colClasses = list(character=c("started_at","start_station_id")))
  z[, date := as.IDate(substr(started_at,1,10))]
  stopifnot(!anyNA(z$date))
  z[date >= "2026-05-01" & date <= "2026-06-30", source := basename(path)]
  z[!is.na(source)]
}))
stopifnot(!anyNA(trips$ride_id), !anyDuplicated(trips$ride_id))
trips[, `:=`(month = month(date), hour = as.integer(substr(started_at,12,13)),
            has_id = !is.na(start_station_id) & nzchar(start_station_id))]
stopifnot(all(trips$hour %in% 0:23))
audit <- trips[, .(n_rides=.N, no_start_id=sum(!has_id)),by=.(source, month)]
stopifnot(sum(audit[month==5,n_rides])==653747L, sum(audit[month==6,n_rides])==762595L)

# Freeze station IDs, coordinates and the graph at the end of May.
sites <- trips[has_id & month==5,
      .(n=.N, name=trimws(start_station_name[1L]),lat=median(start_lat),lon=median(start_lng)),
      by=start_station_id][order(-n,start_station_id)][1:100]
sites <- as.data.frame(sites)
id <- sites$start_station_id
stopifnot(!anyNA(sites), !anyDuplicated(id))
D <- as.matrix(dist(cbind(sites$lat*111.2,sites$lon*82.8)))
dimnames(D) <- list(id,id)
d <- D
diag(d) <- Inf
near <- t(apply(d,1,rank,ties.method="first")) <= 5L
C <- 1L * (near | t(near))
stopifnot(all(rowSums(near)==5),isSymmetric(C),all(diag(C)==0),sum(C)==2*309L,
          isSymmetric(D),all(diag(D)==0),all(D[C==1]>0))

# One start per record regardless of the end station. Midnight labels start each hour.
begin <- as.POSIXct("2026-05-31 00:00:00",tz="America/Chicago")
time <- format(begin + 3600*(0:743),tz="America/Chicago",format="%Y-%m-%d %H:%M:%S")
z <- trips[date >= "2026-05-31" & start_station_id %in% id]
z[, `:=`(i=match(start_station_id,id),j=1L + hour + 24L*as.integer(date-as.IDate("2026-05-31")))]
stopifnot(!anyNA(z$i), all(z$j %in% 1:744), all(substr(z$started_at,1,13)==substr(time[z$j],1,13)))
Y <- matrix(tabulate(z$i + 100L*(z$j-1L),nbins=74400L),nrow=100L,dimnames=list(id,time))
june <- Y[,25:744]
stopifnot(sum(Y)==nrow(z),sum(june)==239650L,sum(june==0)==22066L,
          time[25]=="2026-06-01 00:00:00",time[744]=="2026-06-30 23:00:00",
          identical(as.integer(rowSums(Y)),tabulate(z$i,nbins=100L)),
          identical(as.integer(colSums(Y)),tabulate(z$j,nbins=744L)))
panel <- list(Y=Y,D=D,C=C,sites=sites,time=time)
tmp <- tempfile(tmpdir=out)
saveRDS(panel,tmp)
stopifnot(identical(readRDS(tmp),panel),file.rename(tmp,file.path(out,"panel.rds")))

# No service-status records are linked. Long all-zero spells flag possible downtime.
days <- matrix(rowSums(matrix(as.vector(t(june)),ncol=24L,byrow=TRUE)),nrow=100L,byrow=TRUE)
stopifnot(all(rowSums(days)==rowSums(june)))
gaps <- rbindlist(lapply(seq_len(nrow(Y)), function(i) {
  runs <- rle(unname(Y[i,]==0L))
  ends <- cumsum(runs$lengths)
  ix <- which(runs$values & runs$lengths >= 24L)
  if (!length(ix)) return(NULL)
  data.table(i=i,id=id[i],name=sites$name[i],first_hour=time[ends[ix]-runs$lengths[ix]+1L],
             last_hour=time[ends[ix]],hours=runs$lengths[ix])
}))
fwrite(gaps,file.path(out,"long-zero-runs.csv"))
fwrite(cbind(i=1:100,sites,degree=rowSums(C),june_starts=rowSums(june),
          june_active_days=rowSums(days>0),june_zero_hours=rowSums(june==0)),
       file.path(out,"stations.csv"))
fwrite(audit,file.path(out,"coverage.csv"))
paths <- c(sources,file.path(out,"panel.rds"))
fwrite(data.table(file=basename(paths),bytes=file.size(paths),
       sha256=vapply(paths,function(p) digest::digest(file=p,algo="sha256"),character(1L))),
       file.path(out,"manifest.csv"))
print(audit)
cat("Departures in May 31 history and each week of June, then June 29 and 30\n")
print(tapply(colSums(Y),c(rep(0,24),rep(1:4,each=168),rep(5,48)),sum))
cat("Degree, graph edge distances in km, June daily coverage\n")
print(summary(rowSums(C)))
print(summary(D[C>0 & upper.tri(C)]))
print(table(rowSums(days>0)))
print(gaps)
