# Audit the bundled Orange County working panel without fitting or writing files.
# Clean history means a valid outcome, valid own lag 1 and five same-slot
# workday lags, and valid incoming lags 1 and 480 on this panel's graph.
# The archive supplies May working counts but no May validity indicators.
# We accept those working inputs as available, including fractional entries,
# and flag all 480 dependent training rows in split$may_history_rows. The
# source of the May substitutions cannot be verified from this panel alone.
# No validation or test row needs May prehistory.
pems_audit <- function(panel) {
  x <- panel$workday
  h <- panel$history
  n <- nrow(x$Y)
  k <- ncol(x$Y)
  ok <- x$quality_mask
  tr <- x$split$train
  te <- x$split$test
  stopifnot(n == 1344L, k %in% c(12L, 184L),
            identical(x$split, list(train=1:768, validation=769:1056, test=1057:1344)),
            length(x$series_labels) == k, !anyDuplicated(x$series_labels),
            is.logical(ok), !anyNA(ok), identical(dim(ok), dim(x$Y)))
  for (nm in c("Y_raw", "Y", "lag1_counts", "lag2_counts", "lag480_counts")) {
    v <- x[[nm]]
    stopifnot(identical(dim(v), c(n, k)), all(is.finite(v)), all(v >= 0))
    if (nm != "lag480_counts") stopifnot(all(v == floor(v)))
  }
  # Benchmark working values and clock lags can differ. Its scoring keys,
  # quality mask, raw observations and graph must agree with the GLS panel.
  for (nm in c("series_labels", "time_labels", "split", "Y_raw", "quality_mask",
               "graph", "covariates")) {
    stopifnot(identical(x[[nm]], panel$benchmark[[nm]]))
  }
  stopifnot(all(x$Y[ok] == x$Y_raw[ok]),
            all(x$Y[!ok] == x$lag480_counts[!ok]),
            sum(ok[te, ]) == panel$config$cells,
            sum(ok[te, ]) == if (k == 12L) 3455L else 51544L)

  # Rebuild the retained clock independently. Mondays follow Friday on
  # the workday clock. Fourier terms instead use elapsed calendar time.
  days <- c(sprintf("2026-05-%02d", c(22L, 26:29)),
            sprintf("2026-06-%02d", c(1:5, 8:12, 15:18)))
  slots <- sprintf("%02d:%02d:00", 0:95 %/% 4L, 15L * (0:95 %% 4L))
  clock <- paste(rep(days, each=96L), slots)
  at <- 480L + seq_len(n)
  lags <- 96L * (1:5)
  stopifnot(identical(x$time_labels, clock[at]),
            identical(h$dates$target, x$time_labels), identical(h$lags, lags))
  phase <- 96 * as.numeric(as.Date(substr(clock[at], 1, 10)) - as.Date("2026-06-01")) +
    rep(0:95, 14L)
  fourier <- do.call(cbind, lapply(c(96,48,672,336), function(span) {
    angle <- 2 * pi * phase / span
    cbind(cos(angle), sin(angle))
  }))
  stopifnot(identical(dim(x$covariates), dim(fourier)),
            max(abs(fourier - x$covariates)) < 1e-10)
  may <- x$lag480_counts[1:480, ]
  fractional <- may != floor(may)
  y <- rbind(may, x$Y)
  for (j in c(1L, 2L, 480L)) {
    stopifnot(all(y[at-j, ] == x[[paste0("lag", j, "_counts")]]))
  }
  # May masks are deliberately treated as available here. This sensitivity
  # checks observed predictors only, and cannot remove past imputed state updates.
  available <- rbind(matrix(TRUE, 480L, k), ok)
  own <- ok & available[at-1L, ]
  mean5 <- matrix(0, n, k)
  for (j in lags) {
    stopifnot(identical(h$dates[[paste0("lag", j)]], clock[at-j]))
    mean5 <- mean5 + y[at-j, ]
    own <- own & available[at-j, ]
  }
  mean5 <- mean5 / length(lags)
  center <- mean(log1p(mean5[tr, ]))
  stopifnot(length(h$center) == 1L, abs(h$center - center) < 1e-12,
            identical(dim(h$recent), c(n, k)),
            max(abs(h$recent - (log1p(mean5) - center))) < 1e-12)

  # A[target,source] represents an incoming directed link.
  A <- x$graph$A
  e <- x$graph$edges
  stopifnot(identical(dim(A), c(k,k)), all(A %in% 0:1), all(diag(A) == 0),
            identical(rownames(A), x$series_labels), identical(colnames(A), x$series_labels),
            identical(e$name, x$series_labels), all(e$id == seq_len(k)),
            identical(paste0("segment_", e$segment_id), x$series_labels),
            max(abs(A / pmax(1, rowSums(A)) - x$graph$W)) < 1e-12,
            sum(A) == if (k == 12L) 19L else 254L)
  pairs <- x$pairs
  stopifnot(nrow(pairs) == 2L * (k + sum(A)),
            !anyDuplicated(pairs[c("target","source","lag")]),
            all(pairs$lag %in% c(1L,480L)), all(pairs$source %in% seq_len(k)),
            all(pairs$target %in% seq_len(k)),
            all(pairs$target == pairs$source | A[cbind(pairs$target,pairs$source)] == 1))
  incoming <- rowSums(A)
  upstream <- available[at-1L, ] & available[at-480L, ]
  clean <- own & ((!upstream) %*% t(A) == 0)
  morning <- substr(x$time_labels, 12, 13) %in% c("06","07","08")
  split <- do.call(rbind, lapply(names(x$split), function(period) {
    i <- x$split[[period]]
    am <- i[morning[i]]
    data.frame(period=period, start=x$time_labels[min(i)], end=x$time_labels[max(i)],
               days=length(i)/96L, rows=length(i), cells=length(i)*k,
               valid=sum(ok[i, ]), invalid=sum(!ok[i, ]), morning_valid=sum(ok[am, ]),
               clean_history=sum(clean[i, ]), clean_morning=sum(clean[am, ]),
               valid_with_upstream=sum(ok[i, incoming >= 1]),
               valid_with_multiple=sum(ok[i, incoming >= 2]),
               may_history_rows=sum(i <= 480L))
  }))
  network <- data.frame(detectors=k, links=sum(A),
    cross_freeway=sum(A * outer(e$freeway, e$freeway, "!=")), terms=nrow(pairs),
    no_upstream=sum(incoming == 0L), one_upstream=sum(incoming == 1L),
    multiple_upstream=sum(incoming >= 2L), test_detectors=sum(colSums(ok[te, ]) > 0),
    may_fractional=sum(fractional))
  segments <- data.frame(e, incoming=incoming, outgoing=colSums(A),
    test_valid=colSums(ok[te, ]), test_clean=colSums(clean[te, ]),
    may_fractional=colSums(fractional), row.names=NULL)
  j <- match("segment_437", x$series_labels)
  i <- if (is.na(j)) integer() else te[morning[te]]
  morning437 <- data.frame(row=i, timestamp=x$time_labels[i], observed=x$Y_raw[i, j],
    valid=ok[i, j], mean5=mean5[i, j], lag1=x$lag1_counts[i, j], lag480=x$lag480_counts[i, j])
  list(split=split, network=network, segments=segments, morning437=morning437,
       clean_history=clean)
}
