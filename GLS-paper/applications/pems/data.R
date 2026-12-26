# The Workday index advances through 96 quarter hours per retained date.
pems_profile <- function(profile) {
  pilot <- c(39L,41L,80:84,112L,129:131,155L)
  switch(profile,
    smoke = list(sites=pilot, cells=3455L, iterations=24L, burn=12L, draws=12L),
    pilot = list(sites=pilot, cells=3455L, iterations=15000L, burn=5000L, draws=300L),
    full = list(sites=1:184, cells=51544L, iterations=20000L, burn=15000L, draws=800L),
    stop("Choose --profile=smoke, pilot or full."))
}

pems_history <- function(x, sites) {
  # Rows 1:480 of the supplied lag-480 matrix are the five May workdays.
  series <- rbind(x$lag480_counts[1:480,sites], x$Y[,sites])
  clock <- c(x$timeline$lag480_timestamp[1:480], x$time_labels)
  t <- seq_len(nrow(x$Y)) + 480L
  lags <- 96L * (1:5)
  stopifnot(all(is.finite(series)), all(series >= 0),
            all(diff(as.numeric(as.POSIXct(clock, tz="UTC"))) > 0),
            all(table(substr(clock,1,10)) == 96L),
            identical(clock[t-480L], x$timeline$lag480_timestamp),
            identical(clock[t-96L], x$timeline$lag96_timestamp),
            all(series[t-480L,] == x$lag480_counts[,sites]),
            all(series[t-96L,] == x$lag96_counts[,sites]))
  for (lag in lags)
    stopifnot(all(substr(clock[t-lag],12,19) == substr(clock[t],12,19)))
  mean5 <- Reduce("+", lapply(lags, function(lag) series[t-lag,,drop=FALSE])) / 5
  recent <- log1p(mean5)
  center <- mean(recent[x$split$train,])
  list(recent=recent-center, center=center, lags=lags,
       dates=data.frame(target=clock[t], sapply(lags, function(lag) clock[t-lag]),
                        check.names=FALSE) |> setNames(c("target",paste0("lag",lags))))
}

pems_subset <- function(x, id) {
  keys <- c("Y","Y_raw","quality_mask","lag1_counts","lag2_counts","lag480_counts")
  z <- x[intersect(names(x),c(keys,"series_labels","time_labels","split","covariates","graph"))]
  for (key in intersect(names(z),keys)) z[[key]] <- x[[key]][,id,drop=FALSE]
  z$series_labels <- x$series_labels[id]
  z$graph$edges <- x$graph$edges[id,]
  z$graph$edges$id <- seq_along(id)
  z$graph$A <- x$graph$A[id,id]
  W <- x$graph$W[id,id]
  z$graph$W <- W / ifelse(rowSums(W)>0,rowSums(W),1)
  z
}

pems_data <- function(archive, cfg) {
  tmp <- tempfile("pems-")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive=TRUE))
  unzip(archive, files=c("workday-input.rds","benchmark-input.rds"), exdir=tmp)
  x <- readRDS(file.path(tmp,"workday-input.rds"))
  b <- readRDS(file.path(tmp,"benchmark-input.rds"))
  for (key in c("series_labels","time_labels","split","Y_raw","quality_mask"))
    stopifnot(identical(x[[key]], b[[key]]))
  id <- cfg$sites
  d <- pems_subset(x,id)
  stopifnot(identical(dim(x$Y),c(1344L,184L)), all(lengths(x$split)==c(768,288,288)),
            all(x$time_steps==1), sum(d$quality_mask[d$split$test,])==cfg$cells,
            all(d$Y_raw[d$quality_mask] == d$Y[d$quality_mask]))
  pairs <- subset(x$pairs, source %in% id & target %in% id)
  pairs$source <- match(pairs$source,id)
  pairs$target <- match(pairs$target,id)
  d$pairs <- rbind(transform(pairs,lag=1L),transform(pairs,lag=480L))
  d$pairs$pair_id <- seq_len(nrow(d$pairs))
  stopifnot(nrow(d$pairs)==if(length(id)==12L) 62L else 876L)
  list(workday=d,history=pems_history(x,id),benchmark=pems_subset(b,id))
}
