# SHA-256 of the named raw lag matrices from the pilot, using portable R
# serialization version 2. This checks the series order and every time point.
lag_hash <- c(
  chicago = "823aa065db2e5d66446dc7173b84d3fe4d56cce5f8910ad312f341d494855f16",
  divvy = "b4715bd2e4f3601339ab36276749b016e160256f518d49019635ecdb00713fdf",
  pems = "027692d96798e4405712319d509bf0ae053aca4e08b787a9c12c6464c3921b4b",
  small = "9531a5a84bd37b43cc5c6fad67d9e23c3b543686f0fab98a37ba1d086c513936",
  south = "1cbdc2cc074ae45c1267c984796210e809fd83de42b443e1539cf0cb793860dc",
  winter = "078ffd233a958125f9fb69b174496dcca4837691adf9656659e068e6a6e913b0"
)

# A[target, source] defines directed candidates. Each receiver also has self lags.
pilot_pairs <- function(graph, lags) {
  A <- graph$A
  ij <- which(A > 0 | diag(nrow(A)) == 1L, arr.ind = TRUE)
  x <- do.call(rbind, lapply(lags, function(h)
    data.frame(target = as.integer(ij[, 1]), source = as.integer(ij[, 2]),
               lag = as.integer(h), affinity = 1)))
  x <- x[order(x$target, x$lag, x$source), ]
  rownames(x) <- NULL
  x$pair_id <- seq_len(nrow(x))
  x$pair <- paste0(graph$edges$name[x$source], " -> ", graph$edges$name[x$target],
                   " [lag ", x$lag, "]")
  x
}

pilot_input <- function(name, ap) {
  stopifnot(name %in% names(lag_hash))
  history <- mask <- NULL
  if (name == "pems") {
    p <- file.path(ap, "pems")
    files <- file.path(p, c("workstation/pems-orange-county-workdays.zip", "data.R"))
    source(files[2], local = TRUE)
    a <- pems_data(files[1], pems_profile("pilot"))
    d <- a$workday
    Y <- d$Y
    colnames(Y) <- d$series_labels
    graph <- d$graph
    Q <- d$covariates
    tr <- d$split$train
    te <- d$split$test
    time <- d$time_labels
    mask <- d$quality_mask[te, ]
    history <- a$history$recent
    seasonal <- expm1(history + a$history$center)
    lag_counts <- list("1" = d$lag1_counts, "480" = d$lag480_counts)
    stopifnot(sum(mask) == 3455L, all(d$lag1_counts[-1, ] == head(Y, -1)),
              all(d$lag480_counts[-(1:480), ] == head(Y, -480)))
  } else if (name %in% c("divvy", "winter")) {
    p <- file.path(ap, "divvy")
    files <- file.path(p, c("workstation/divvy-24-od-202511-202610-workdays.zip",
                            "workstation/october-lag-history.csv", "gls/design.R"))
    source(files[3], local = TRUE)
    a <- divvy_panel(dirname(files[1]))
    month <- substr(a$clock, 1, 7)
    start <- if (name == "divvy") "2026-06" else "2025-12"
    end <- if (name == "divvy") "2026-08" else "2026-02"
    i <- which(a$weekday & month >= start & month <= end)
    time <- a$clock[i]
    tr <- which(month[i] < end)
    te <- which(month[i] == end)
    Y <- a$y[i, ]
    graph <- gls_graph(data.frame(name = colnames(Y)), a$A)
    Q <- model.matrix(~factor(substr(time,12,13))+factor(format(as.Date(time),"%u")))[, -1, drop = FALSE]
    # Subtract delays *before* weekday selection. Monday can use Sunday.
    lags <- c(1L, 2L, 3L, 4L, 8L, 56L)
    lag_counts <- setNames(lapply(lags, function(h) a$y[i - h, ]), as.character(lags))
    seasonal <- Y * NA_real_
    slot <- substr(time, 12, 13)
    for (t in te) {
      prev <- tail(which(seq_along(time) < t & slot == slot[t]), 5L)
      seasonal[t, ] <- colMeans(Y[prev, ])
    }
  } else {
    p <- file.path(ap, "chicago-crime")
    files <- file.path(p, c("data/panel144/counts_monthly.csv",
                            "data/panel144/adjacency_binary.csv", "study/design.R"))
    source(files[3], local = TRUE)
    counts <- read.csv(files[1], check.names = FALSE)
    A <- as.matrix(read.csv(files[2], row.names = 1, check.names = FALSE))
    id <- seq_len(switch(name, small = 20L, south = 36L, chicago = 144L))
    raw <- as.matrix(counts[, id + 2L])
    stopifnot(identical(colnames(raw), colnames(A)[id]), identical(rownames(A), colnames(A)))
    i <- 13:72
    time <- counts$date[i]
    Y <- raw[i, ]
    graph <- gls_graph(data.frame(name = colnames(Y)), A[id, id])
    Q <- cbind(trend = (i - 30)/18, sin12 = sin(2*pi*i/12), cos12 = cos(2*pi*i/12))
    tr <- 1:36
    te <- 49:60
    lag_counts <- list("1" = raw[i - 1, ], "2" = raw[i - 2, ])
    history <- chicago_history(raw)
    seasonal <- t(vapply(i, function(t) colMeans(raw[t - (1:12), ]), numeric(length(id))))
  }
  if (is.null(mask)) mask <- matrix(TRUE, length(te), ncol(Y))
  if (!is.null(history)) {
    colnames(history) <- colnames(Y)
    stopifnot(max(abs(history - (log1p(seasonal) - mean(log1p(seasonal[tr, ]))))) < 1e-12)
  }
  lag_counts <- lapply(lag_counts, function(z) {
    stopifnot(identical(dim(z), dim(Y)), is.null(colnames(z)) || identical(colnames(z), colnames(Y)))
    colnames(z) <- colnames(Y)
    z
  })
  hash <- digest::digest(lag_counts, algo = "sha256", serializeVersion = 2)
  if (hash != lag_hash[[name]]) stop("The raw lag matrices differ from the pilot for ", name)
  pairs <- pilot_pairs(graph, as.integer(names(lag_counts)))
  stopifnot(identical(as.character(graph$edges$name), colnames(Y)), nrow(Q) == nrow(Y),
            !is.unsorted(time, strictly = TRUE), max(tr) < min(te), !anyNA(mask))
  sources <- tools::md5sum(files)
  names(sources) <- substring(files, nchar(ap) + 2L)
  list(name = name, revision = "ac3e210b4475c3c8ce85286bf1f855d56dcd5127",
       Y = Y, graph = graph, Q = Q, tr = tr, te = te, pre = lag_counts[["1"]][1, , drop = FALSE],
       time = time, seasonal = seasonal[te, ], mask = mask, sources = sources,
       pairs = pairs, lag_counts = lag_counts, history = history)
}
