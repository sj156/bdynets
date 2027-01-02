# Frozen count panels for the two-discount applications. The data hashes
# refer to the same panels used for the corresponding retrospective pilots.
load_panel <- function(panel, root) {
  old <- file.path(root, "..", "four-models", "data")
  path <- switch(panel,
    chicago = file.path(old, "large.rds"),
    divvy = file.path(root, "data", "divvy-annual.rds"),
    pems = file.path(old, "pemsFull.rds"),
    stop("Choose chicago, divvy or pems."))
  expected <- switch(panel,
    chicago = "1695c676e56f5be0a7975ecd2ebb94170d023d3e98b32ab75618c4bc46c2b5c1",
    divvy = "b6f19738a120c56b22387546462c7a8e19395cb2ec29a68fd181c9ee439f481a",
    pems = "5e804ff3f851f9ecb80ca78494c04954d10d78d3b5aa29644ccf8049a02451a5")
  if (!file.exists(path)) stop("Missing input panel ", path)
  if (!identical(digest::digest(file = path, algo = "sha256"), expected))
    stop("Input panel differs from the frozen ", panel, " data at ", path)

  d <- readRDS(path)
  ids <- colnames(d$Y)
  A <- d$graph$A
  ij <- with(d$pairs, cbind(target, source))
  lags <- switch(panel, chicago = 1:2, divvy = c(1, 2, 3, 4, 8, 56), pems = c(1, 480))
  stopifnot(identical(panel, d$app), all(is.finite(d$Y)), all(d$Y >= 0),
            length(d$time) == nrow(d$Y), !is.unsorted(d$time, strictly = TRUE),
            nrow(d$Q) == nrow(d$Y), all(is.finite(d$Q)),
            identical(dim(d$mask), c(length(d$te), ncol(d$Y))),
            identical(d$mask, d$quality[d$te, ]), all(rowSums(d$mask) > 0),
            identical(ids, d$graph$edges$name), !anyDuplicated(ids),
            identical(rownames(A), ids), identical(colnames(A), ids),
            all(A %in% 0:1), all(diag(A) == 0),
            identical(names(d$lag_counts), as.character(lags)),
            all(vapply(d$lag_counts, function(z) identical(dim(z), dim(d$Y)), logical(1))),
            nrow(d$pairs) == length(lags) * (ncol(d$Y) + sum(A)),
            all(d$pairs$lag %in% lags), !anyDuplicated(d$pairs[c("target", "source", "lag")]),
            all(A[ij] == (ij[, 1] != ij[, 2])))

  dates <- d$time
  if (panel == "chicago") {
    # The supplied graph records binary adjacency. W normalises its rows.
    # During 2016 the filter updates on observations before scoring 2017.
    dates <- as.Date(d$time)
    stopifnot(identical(dim(d$Y), c(72L, 552L)), all(d$mask),
              identical(d$tr, 1:48), identical(d$te, 61:72),
              identical(dates, seq(as.Date("2012-01-01"), by = "month", length.out = 72L)),
              sum(d$Y[49:60, ]) == 2628, sum(d$Y[d$te, ]) == 2599,
              all(A == t(A)), sum(A) == 2678, all(rowSums(A) > 0),
              all(d$graph$W == A / rowSums(A)), all(d$pairs$affinity == 1),
              all(diff(d$Q[48:72, 1]) == 0))
    for (k in lags)
      stopifnot(identical(d$lag_counts[[k]][(k + 1L):72, ], d$Y[1:(72L - k), ]))
    trailing <- t(vapply(13:72, function(i)
      log1p(colMeans(d$Y[(i - 12L):(i - 1L), ])), numeric(ncol(d$Y))))
    stopifnot(diff(range(trailing - d$history[13:72, ])) < 1e-12)
  } else if (panel == "divvy") {
    # Lag counts use the full three-hour calendar before filtering workdays.
    # Compare local labels on a uniform clock, including the weekly lag.
    stopifnot(identical(dim(d$Y), c(2336L, 24L)), ncol(d$Q) == 11L,
              identical(d$tr, 1:344), identical(d$te, 345:2336),
              all(d$mask), sum(d$Y[d$te, ]) == 743368,
              sum(A) == 82, is.null(d$history))
    clock <- as.numeric(as.POSIXct(d$time, format = "%Y-%m-%d %H:%M:%S", tz = "UTC"))
    for (k in lags) {
      previous <- match(clock - k * 10800, clock)
      available <- !is.na(previous)
      stopifnot(any(available), all(d$lag_counts[[as.character(k)]][available, ] ==
                                    d$Y[previous[available], ]))
    }
  } else {
    # Preserve all 184 detectors and the intervening three workdays.
    # Use the quality mask only for scoring, including before taking totals.
    stopifnot(identical(dim(d$Y), c(1344L, 184L)), ncol(d$Q) == 8L,
              identical(d$tr, 1:768), identical(d$te, 1057:1344),
              sum(d$mask) == 51544, sum(colSums(d$mask) > 0) == 181,
              sum(d$Y[d$te, ] * d$mask) == 53715366)
    counts <- rbind(d$lag_counts[["480"]][1:480, ], d$Y)
    i <- seq_len(nrow(d$Y)) + 480L
    for (k in lags)
      stopifnot(all(d$lag_counts[[as.character(k)]] == counts[i - k, ]))
    trailing <- log1p(Reduce("+", lapply(96L * (1:5), function(k) counts[i - k, ])) / 5)
    stopifnot(max(abs(d$history - (trailing - mean(trailing[d$tr, ])))) < 1e-12)
  }

  list(Y = d$Y, graph = d$graph, Q = d$Q, tr = d$tr, te = d$te, dates = dates,
       extra = d[c("pairs", "lag_counts", "history")], mask = d$mask, quality = d$quality, sha256 = expected)
}
