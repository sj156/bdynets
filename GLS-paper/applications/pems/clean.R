# Retrospective sensitivity subset. The supplied June validity mask is the
# only selection criterion. Zero runs are descriptive and never decide inclusion.
pems_zero_runs <- function(y, times, labels, period, valid=NULL) {
  clock <- as.numeric(as.POSIXct(times,tz="UTC"))
  stopifnot(length(clock)==nrow(y),all(diff(clock)>0))
  rows <- lapply(seq_len(ncol(y)),function(j) {
    ix <- which(y[,j]==0)
    if (!length(ix)) return(NULL)
    # Split at gaps in wall time, including weekends.
    start <- c(TRUE,diff(clock[ix])!=900)
    end <- c(start[-1],TRUE)
    data.frame(detector=labels[j],period=period,start=times[ix[start]],
      end=times[ix[end]],intervals=diff(c(which(start),length(ix)+1L)),
      valid_intervals=if(is.null(valid)) NA_integer_ else
        as.integer(rowsum(as.integer(valid[ix,j]),cumsum(start))))
  })
  do.call(rbind,rows)
}

pems_clean <- function(panel) {
  x <- panel$workday
  history <- x$lag480_counts[1:480,,drop=FALSE]
  audit <- data.frame(original_id=seq_along(x$series_labels), detector=x$series_labels,
    station_id=x$graph$edges$station_id,
    invalid_june=colSums(is.na(x$quality_mask) | !x$quality_mask),
    zeros_june=colSums(x$Y_raw==0,na.rm=TRUE),
    zeros_history=colSums(history==0,na.rm=TRUE))
  audit$retained <- audit$invalid_june==0L
  runs <- rbind(pems_zero_runs(history,panel$history$dates$lag480[1:480],
                              x$series_labels,"May working lag"),
                pems_zero_runs(x$Y_raw,x$time_labels,x$series_labels,
                               "June raw",x$quality_mask))
  id <- which(audit$retained)
  stopifnot(length(id)>1L)
  audit$clean_id <- match(audit$original_id,id)
  d <- pems_subset(x,id)
  b <- pems_subset(panel$benchmark,id)
  pairs <- x$pairs
  pairs <- pairs[pairs$source %in% id & pairs$target %in% id,,drop=FALSE]
  pairs$source <- match(pairs$source,id)
  pairs$target <- match(pairs$target,id)
  pairs$pair_id <- seq_len(nrow(pairs))
  d$pairs <- pairs
  # Recenter using only the retained training panel.
  h <- panel$history
  v <- h$recent[,id,drop=FALSE]+h$center
  h$center <- mean(v[d$split$train,])
  h$recent <- v-h$center
  for (z in list(d,b)) {
    stopifnot(all(z$quality_mask),all(z$Y==z$Y_raw),all(is.finite(z$Y) & z$Y>=0),
              identical(z$series_labels,audit$detector[id]),
              all(abs(rowSums(z$graph$W)-(rowSums(z$graph$W)>0))<1e-8))
    for (key in grep("^lag.*counts$",names(z),value=TRUE))
      stopifnot(all(is.finite(z[[key]]) & z[[key]]>=0))
  }
  stopifnot(identical(d$Y,b$Y),sum(pairs$source==pairs$target)==2L*length(id))
  list(workday=d,benchmark=b,history=h,audit=audit,zero_runs=runs)
}
