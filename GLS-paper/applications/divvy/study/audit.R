#!/usr/bin/env Rscript
# Reconstruct the frozen paper/slide comparison without loading bdynets or fitting.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !nzchar(args[1L]))
  stop("Use the study driver with --action=audit")
out <- args[[1L]]
manifest <- read.csv("SHA256.csv")
manifest$path <- file.path(paper,manifest$source)
stopifnot(nrow(manifest) == 10L, !anyDuplicated(manifest$path), all(file.exists(manifest$path)))
actual <- vapply(manifest$path, function(p) digest::digest(file = p, algo = "sha256"), "")
if (any(actual != manifest$sha256))
  stop("Archive identity mismatch in ", paste(manifest$path[actual != manifest$sha256], collapse = ", "))

annual <- file.path(datadir,"divvy-24-od-202511-202610-workdays.zip")
summer <- file.path(datadir,"divvy-summer-common-inputs.zip")
zread <- function(z, file, ...) read.csv(unz(z, file), ...)
counts <- zread(annual, "counts.csv")
clock <- zread(annual, "calendar-history.csv")
edges <- zread(annual, "edges.csv")
a <- as.matrix(zread(annual, "A.csv", header = FALSE))
ids <- edges$Edge
stopifnot(identical(ids, sprintf("e%02d", 1:24)),
          identical(edges, zread(summer, "edges.csv")),
          identical(a, as.matrix(zread(summer, "A.csv", header = FALSE))),
          all(a == outer(edges$a, edges$b, "==")), sum(a) == 82L,
          nrow(counts) == 2080L, sum(counts[ids]) == 770335L,
          !anyDuplicated(clock$timestamp), sum(clock$is_workday) == 2080L,
          identical(clock$timestamp[clock$is_workday == 1], counts$timestamp),
          all(as.matrix(clock[clock$is_workday == 1, ids]) == as.matrix(counts[ids])))
# Verify time, route and all six primary lag columns against the full clock,
# retaining weekend predictors. Use the paper's explicit dates for scoring.
tab <- do.call(rbind, lapply(c("training", "validation", "evaluation"),
                             function(k) zread(summer, paste0(k, ".csv"))))
ts <- counts$timestamp[substr(counts$timestamp, 1, 7) %in% sprintf("2026-%02d", 6:8)]
stopifnot(length(ts) == 528L, identical(tab$timestamp, rep(ts, each = 24L)),
          identical(tab$edge, rep(ids, length(ts))))
ij <- cbind(match(tab$timestamp, clock$timestamp), match(tab$edge, ids))
panel <- as.matrix(clock[ids])
stopifnot(all(tab$observed == panel[ij]))
for (k in c(1L, 2L, 3L, 4L, 8L, 56L))
  stopifnot(all(tab[[paste0("lag_", k)]] == panel[cbind(ij[,1] - k, ij[,2])]))
aug <- counts[substr(counts$timestamp, 1L, 7L) == "2026-08", ]
y <- as.matrix(aug[ids])
stopifnot(nrow(y) == 168L, length(y) == 4032L)
pilot <- read.csv(file.path(paper,"manuscript/inputs/calendar.csv"))
other <- read.csv(file.path(paper,"manuscript/inputs/divvy-competitors.csv"))
labels <- c("Graph-WaveNet" = "Graph WaveNet", STGCN = "STGCN", PNAR1 = "PNAR(1)",
            PNAR2 = "PNAR(2)", "Ridge-PNAR2" = "Ridge PNAR(2)",
            "Threshold-NAR" = "Threshold NAR", "sa-PGSS" = "sa-PGSS")
stopifnot(nrow(other) == 14L, !anyDuplicated(other[c("horizon_hours", "method")]),
          !anyDuplicated(pilot[c("id","model")]))
rows <- days <- list()
for (h in c(3L, 24L)) {
  f <- readRDS(file.path(paper,if(h==3) "applications/divvy/figures-6-7/inputs" else "manuscript/inputs",sprintf("divvy-forecast-%dh-4500.rds",h)))
  s <- readRDS(file.path(paper,"manuscript/inputs",sprintf("divvy-scores-%dh-4500.rds",h)))
  stopifnot(identical(f$timestamp, aug$timestamp), identical(f$ids, ids),
            all(vapply(f[c("mean", "pred_lower", "pred_upper")], function(m)
              identical(dim(m), dim(y)) && all(is.finite(m)), TRUE)),
            all(f$pred_lower <= f$pred_upper), f$draws == 4500L,
            s$n_rates == length(y) * f$draws, s$at_bounds == 0L)
  err <- y - f$mean
  daily <- tapply(rowMeans(abs(err)), substr(aug$timestamp, 1L, 10L), mean)
  point <- c(mean(abs(err)), sqrt(mean(err^2)), s$scores["route","nlp"],
             100 * mean(y >= f$pred_lower & y <= f$pred_upper), mean(f$pred_upper - f$pred_lower),
             mean(abs(rowSums(err))), sqrt(mean(rowSums(err)^2)))
  base <- pilot[pilot$id == paste0("divvy", h) & pilot$model == "Vanilla", 3:5]
  stopifnot(nrow(base) == 1, max(abs(as.numeric(base) - point[1:3])) < 1e-10,
            max(abs(point - c(s$scores["route", ], s$scores["total", 1:2]))) < 1e-10,
            abs(s$cross_share - (1 - sum(err^2) / sum(rowSums(err)^2))) < 1e-10,
            identical(names(daily), names(s$daily_mae)), max(abs(daily - s$daily_mae)) < 1e-10)
  days[[as.character(h)]] <- data.frame(horizon_hours = h, date = names(daily),
                                         mae = as.numeric(daily), cells = 192L)
  adaptive <- pilot[pilot$id == paste0("divvy", h) & pilot$model == "hierarchical", 3:5]
  b <- other[other$horizon_hours == h, ]
  stopifnot(nrow(adaptive) == 1, nrow(b) == 7L, setequal(names(labels), b$method))
  b <- b[match(names(labels), b$method), ]
  metrics <- rbind(point, c(as.numeric(adaptive), rep(NA_real_, 4)), as.matrix(b[, 3:9]))
  colnames(metrics) <- c("mae", "rmse", "nlpd", "coverage_pct", "mean_width", "total_mae", "total_rmse")
  rows[[as.character(h)]] <- data.frame(
    horizon_hours = h, cells = length(y), method = c("GLS / GLSS", "Adaptive GLS", unname(labels)),
    evidence = c("archived full fit, point errors and route intervals rescored",
                 "archived pilot, reused August", rep("archived comparison", 7)),
    metrics, row.names = NULL)
}

co <- readRDS(file.path(paper,"manuscript/inputs/divvy-lag-coefficients.rds"))
incoming <- ids[which(a[1,] == 1)]
stopifnot(all(co$target == "e01"), all(co$lag == 1L), nrow(co) == 10400L,
          setequal(co$source, c("e01", incoming)), all(table(co$timestamp, co$source) == 1L),
          identical(sort(unique(co$timestamp)), counts$timestamp))
co$month <- substr(co$timestamp, 1, 7)
co$season <- ifelse(substr(co$month,6,7) %in% c("12","01","02"), "DJF",
                    ifelse(substr(co$month,6,7) %in% c("06","07","08"), "JJA", NA_character_))
co$origin <- edges$origin_display_name[match(co$source, ids)]
co$slots <- 1L
summarize <- function(group) {
  by <- co[c("source", "origin", "target", "retained", group)]
  m <- aggregate(co["mean_theta"], by, mean)
  n <- aggregate(co["slots"], by, sum)
  merge(m, n, by = names(by))
}
monthly <- summarize("month")
seasonal <- summarize("season")
stopifnot(nrow(monthly) == 60L, nrow(seasonal) == 10L)
manifest$path <- manifest$source
tables <- list("forecast.csv" = do.call(rbind, rows), "gls-daily-mae.csv" = do.call(rbind, days),
               "monthly.csv" = monthly, "seasons.csv" = seasonal, "input-hashes.csv" = manifest)
if (!dir.exists(out)) dir.create(out, recursive = TRUE)
for (nm in names(tables)) write.csv(tables[[nm]], file.path(out, nm), row.names = FALSE)
message("Historical audit passed. 2,080 slots, 24 routes, 4,032 August counts per horizon. No fits performed.")
