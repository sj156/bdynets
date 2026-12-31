#!/usr/bin/env Rscript
# Independent reconstruction from the manuscript's calendar clock. No fit,
# data rebuild, writes, or existing model library needed.
args <- commandArgs(TRUE)
if (length(args) > 1L) stop("Usage: verify-workdays.R [path/to/divvy/workstation]")
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
root <- dirname(normalizePath(script, mustWork = TRUE))
data_dir <- file.path(root, "data")
archive <- if (length(args)) path.expand(args[1L]) else file.path(root, "..", "divvy", "workstation")
archive <- normalizePath(archive, mustWork = TRUE)
zip <- file.path(archive, "divvy-24-od-202511-202610-workdays.zip")
pre <- file.path(archive, "october-lag-history.csv")
sha <- function(path) digest::digest(file = path, algo = "sha256")
stopifnot(sha(zip) == "d38f90439f49453754b331889eca06c14815569522cf1dc1dcdae1e25c4540c2",
          sha(pre) == "e9398748739ea5bca99a872f06593b367ede2a40466ff7a345ea84b43ef77ed7")

# Verify the declared recurring observed holidays independently of the builder.
holidays <- c("2025-11-11", "2025-11-27", "2025-12-25", "2026-01-01", "2026-01-19",
              "2026-02-16", "2026-05-25", "2026-06-19", "2026-07-03", "2026-09-07",
              "2026-10-12")
days <- seq(as.Date("2025-11-01"), as.Date("2026-10-31"), by = "day")
weekday <- as.integer(format(days, "%u")) <= 5L
holiday <- as.character(days) %in% holidays
workday <- weekday & !holiday
calendar <- read.csv(file.path(data_dir, "divvy-calendar.csv"), stringsAsFactors = FALSE)
stopifnot(all(c("date","is_weekday","is_holiday","is_workday","holiday") %in% names(calendar)),
          identical(calendar$date, as.character(days)), all(calendar$is_weekday == weekday),
          all(calendar$is_holiday == holiday), all(calendar$is_workday == workday),
          all(!is.na(calendar$holiday[holiday]) & nzchar(calendar$holiday[holiday])),
          sum(weekday) == 260L, sum(holiday) == 11L, sum(workday) == 249L)

read_archived <- function(file, ...) read.csv(unz(zip, file), stringsAsFactors = FALSE, ...)
routes <- read_archived("edges.csv")
id <- sprintf("e%02d", 1:24)
adjacency <- outer(routes$a, routes$b, "==")
stopifnot(identical(routes$Edge, id), sum(adjacency) == 82L, all(rowSums(adjacency) > 0L),
          all(adjacency == as.matrix(read_archived("A.csv", header = FALSE))))
clock <- read_archived("calendar-history.csv")
original <- read_archived("counts.csv")
cols <- c("timestamp", id)
raw <- rbind(read.csv(pre)[cols], clock[cols])
Y <- as.matrix(raw[id])
# Synthetic UTC arithmetic preserves local slot labels across DST boundaries.
hours <- seq(0L, 21L, by = 3L)
expected <- paste(rep(seq(days[1L] - 7L, max(days), by = "day"), each = 8L),
                  sprintf("%02d:00:00", hours))
stopifnot(identical(raw$timestamp, expected), all(is.finite(Y)), all(Y >= 0 & Y == floor(Y)),
          identical(clock$timestamp[rep(weekday, each = 8L)], original$timestamp),
          all(as.matrix(clock[rep(weekday, each = 8L), id]) == as.matrix(original[id])),
          sum(as.matrix(original[id])) == 770335L)
accepted <- as.character(days[workday])
annual <- read.csv(file.path(data_dir, "divvy-workdays.csv"), stringsAsFactors = FALSE)
retained <- rep(workday, each = 8L)
stopifnot(nrow(annual) == 1992L, identical(names(annual), c(cols, "is_holiday", "is_workday")),
          identical(annual$timestamp, clock$timestamp[retained]),
          all(annual$is_holiday == 0L), all(annual$is_workday == 1L),
          all(as.matrix(annual[id]) == as.matrix(clock[retained, id])))
cat("Verified", nrow(annual), "annual slots and", sum(as.matrix(annual[id])), "departures.\n")
offsets <- c(1L, 2L, 3L, 4L, 8L, 56L)
windows <- list(winter = c("2025-12","2026-02"), may = c("2026-03","2026-05"),
                divvy = c("2026-06","2026-08"), sep = c("2026-07","2026-09"))
manifest <- read.csv(file.path(data_dir, "manifest.csv"), stringsAsFactors = FALSE)
matches <- function(x, y) identical(dim(x), dim(y)) && all(x == y)

check_window <- function(key) {
  file <- file.path(data_dir, paste0(key, ".rds"))
  d <- readRDS(file)
  m <- manifest[manifest$key == key, ]
  span <- windows[[key]]
  month <- substr(accepted, 1L, 7L)
  dates <- accepted[month >= span[1L] & month <= span[2L]]
  time <- paste(rep(dates, each = 8L), sprintf("%02d:00:00", hours))
  tr <- which(substr(time, 1L, 7L) < span[2L])
  te <- which(substr(time, 1L, 7L) == span[2L])
  location <- match(time, raw$timestamp)
  obs <- Y[location, , drop = FALSE]
  stopifnot(nrow(m) == 1L, m$sha256 == sha(file), m$train == length(tr),
            m$origins == length(te), m$valid == length(te) * 24L,
            d$app == "divvy", d$name == key, identical(d$time, time),
            identical(d$tr, tr), identical(d$te, te), identical(colnames(d$Y), id),
            matches(d$Y, obs), matches(d$pre, Y[location[1L] - 1L, , drop = FALSE]),
            is.null(d$history), is.logical(d$quality), identical(dim(d$quality), dim(obs)),
            all(d$quality), is.logical(d$mask), identical(dim(d$mask), c(length(te), 24L)),
            all(d$mask), identical(d$graph$edges$name, id), matches(d$graph$A, adjacency),
            matches(d$graph$W, adjacency / rowSums(adjacency)))
  # Factor treatment contrasts with midnight and Monday as the reference levels.
  slot <- as.integer(substr(time, 12L, 13L))
  day <- as.integer(format(as.Date(substr(time, 1L, 10L)), "%u"))
  Q <- cbind(outer(slot, hours[-1L], "=="), outer(day, 2:5, "=="))
  stopifnot(matches(d$Q, Q), identical(names(d$lag_counts), as.character(offsets)))
  # At each offset the full dictionary is the directed adjacency plus self lags.
  pairs <- d$pairs
  eligible <- adjacency | diag(TRUE, 24L)
  stopifnot(nrow(pairs) == 636L, all(pairs$affinity == 1),
            all(pairs$source %in% 1:24), all(pairs$target %in% 1:24),
            all(pairs$lag %in% offsets), !anyDuplicated(pairs[c("target","source","lag")]),
            all(eligible[cbind(pairs$target, pairs$source)]))
  stamp <- as.POSIXct(time, tz = "UTC")
  holiday_lags <- 0L
  for (h in offsets) {
    prior <- format(stamp - h * 10800, "%Y-%m-%d %H:%M:%S", tz = "UTC")
    ix <- match(prior, raw$timestamp)
    x <- d$lag_counts[[as.character(h)]]
    stopifnot(all(ix == location - h), all(ix < location), identical(colnames(x), id),
              matches(x, Y[ix, , drop = FALSE]))
    holiday_lags <- holiday_lags + sum(substr(prior, 1L, 10L) %in% holidays)
  }
  # Eight slots on every retained date. Averaging the same slot one to five
  # retained days back also checks that earlier observed test days enter causally.
  seasonal <- Reduce("+", lapply(1:5, function(k) obs[te - k * 8L, , drop = FALSE])) / 5
  stopifnot(holiday_lags > 0L, matches(d$seasonal, seasonal))
  data.frame(panel = key, training_slots = length(tr), test_slots = length(te),
             cells = length(te) * 24L, holiday_lag_values = holiday_lags * 24L)
}

report <- do.call(rbind, lapply(names(windows), check_window))
stopifnot(identical(report$training_slots, c(336L,352L,344L,344L)),
          identical(report$test_slots, c(152L,160L,168L,168L)), sum(report$cells) == 15552L)
print(report, row.names = FALSE)
cat("Verified all Divvy responses, graph terms, calendar covariates, physical lags, masks and five-workday reference forecasts.\n")

# Cross-check the formal panel against the separate, long-format summer export.
# Its file boundaries are monthly. Apply the manuscript's July 16 split here.
summer <- file.path(archive, "divvy-summer-common-inputs.zip")
stopifnot(sha(summer) == "d23847094519556fa93f40bfea9c938c1be1bb63bc896ca8ba9c46d1bd217cb8")
x <- do.call(rbind, lapply(c("training", "validation", "evaluation"), function(k)
  read.csv(unz(summer, paste0(k, ".csv")), stringsAsFactors = FALSE)))
x <- x[!substr(x$timestamp, 1L, 10L) %in% holidays, ]
d <- readRDS(file.path(data_dir, "divvy.rds"))
stopifnot(identical(x$timestamp, rep(d$time, each = 24L)),
          identical(x$edge, rep(id, nrow(d$Y))), all(x$observed == c(t(d$Y))))
for (h in names(d$lag_counts))
  stopifnot(all(x[[paste0("lag_", h)]] == c(t(d$lag_counts[[h]]))))
role <- rep("", length(days))
role[workday & days >= "2026-06-01" & days <= "2026-07-15"] <- "estimation"
role[workday & days >= "2026-07-16" & days <= "2026-07-31"] <- "validation"
role[workday & days >= "2026-08-01" & days <= "2026-08-31"] <- "evaluation"
slots <- rep(role[nzchar(role)], each = 8L)
stopifnot(identical(calendar$summer_role, role), identical(d$validation, 249:344),
          identical(which(slots == "validation"), d$validation),
          identical(which(slots != "evaluation"), d$tr),
          identical(which(slots == "evaluation"), d$te),
          sum(d$Y[d$tr, ]) == 190388L, sum(d$Y[d$te, ]) == 99046L)
cat("Summer export matches all 12,288 responses and 73,728 lag values.",
    "Verified 248 estimation, 96 validation and 168 evaluation slots.\n")
