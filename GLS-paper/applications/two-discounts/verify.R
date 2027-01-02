# Fast design checks. Optionally pass the job store of a completed smoke run
# to validate its draws, tabulated discounts, intervals and point forecasts.
file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- dirname(normalizePath(file, mustWork = TRUE))
for (name in c("engine.R", "design.R", "panels.R", "forecast.R")) source(file.path(root, name))
invisible(check_archive(root))
data <- lapply(setNames(panels, panels), load_panel, root = root)
study <- function(...) schedule(arguments(c(...)), data)
full <- study("--profile=full")
stopifnot(nrow(full) == 12L, all(table(full$panel, full$method) == 1L),
          all(full$chains == 8L), all(full$warmup == 300L), all(full$retained == 20000L),
          all(full$forecasts == 16000L), all(full$lag_lower == .90), all(full$level_lower == .80),
          identical(forecast_ids(full[1L, ]), seq.int(6L, 160000L, by = 10L)),
          all(study("--profile=staged")$profile == ifelse(full$panel == "pems", "screen", "full")),
          !any(study("--profile=full", "--level-lower=.40")$folder %in% full$folder),
          !any(study("--profile=full", "--lag-lower=.40")$folder %in% full$folder))
message("Verified full schedule, input panels and balanced selection of forecast draws")

verify_smoke <- function(job) {
  folder <- job$folder
  if (!file.exists(file.path(folder, "receipt.rds"))) stop("Incomplete smoke job at ", folder)
  verify_forecast(folder)
  f <- readRDS(file.path(folder, "fit.rds"))
  result <- readRDS(file.path(folder, "result.rds"))
  joint <- read.csv(file.path(folder, "diagnostics", "discount-joint.csv"))
  boundary <- read.csv(file.path(folder, "diagnostics", "discount-boundary.csv"))
  rolling <- read.csv(file.path(folder, "rolling.csv"))
  cells <- read.csv(file.path(folder, "individual.csv"))
  d <- data[[job$panel]]
  counts <- d$Y[d$te, , drop = FALSE]
  same <- function(x, y) isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = 1e-10))
  stopifnot(result$profile == "smoke", result$method == job$method, result$panel == job$panel,
            result$draws == 16L, length(unique(vapply(f$chains, "[[", 0, "worker_pid"))) == 8L,
            nrow(joint) == 9L*200L, sum(joint$draws[joint$chain == 0]) == 64L,
            all(tapply(joint$draws[joint$chain > 0], joint$chain[joint$chain > 0], sum) == 8L),
            all(boundary$flagged == (boundary$probability >= .50)),
            nrow(rolling) == length(d$te), nrow(cells) == sum(d$mask),
            all(rolling$date == as.character(d$dates[d$te])),
            all(cells$observed == counts[d$mask]), all(rolling$observed == rowSums(counts*d$mask)),
            same(rolling$mean, rowsum(cells$mean, cells$date, reorder = FALSE)[
              match(rolling$date, unique(cells$date)), ]),
            all(rolling$inside == (rolling$observed >= rolling$lo & rolling$observed <= rolling$hi)),
            same(result$total_mae, mean(abs(rolling$observed - rolling$mean))),
            same(result$cell_crps, mean(cells$crps)))
  message("Verified ", job$panel, " ", job$method)
}

args <- commandArgs(TRUE)
if (length(args)) {
  stopifnot(length(args) == 1L)
  smoke <- study("--profile=smoke", paste0("--storage=", args))
  for (i in seq_len(nrow(smoke))) verify_smoke(smoke[i, ])
}
