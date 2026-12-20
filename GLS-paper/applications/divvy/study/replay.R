#!/usr/bin/env Rscript
# Read-only replay of the original annual fit. No sampler or restart calls.
# Use --action=replay --archive=/path/to/annual-gls
args <- commandArgs(TRUE)
if (length(args) != 2L || any(!nzchar(args)))
  stop("Supply --archive=/path/to/annual-gls")
annual <- normalizePath(args[1L], winslash = "/", mustWork = TRUE)
out <- path.expand(args[2L])
if (file.exists(out) && (!dir.exists(out) || length(list.files(out, all.files = TRUE, no.. = TRUE))))
  stop("Choose a new or empty replay output directory.")
# Resolve the nearest existing parent, including symlinks, before making folders.
parent <- out
while (!file.exists(parent) && dirname(parent) != parent) parent <- dirname(parent)
parent <- normalizePath(parent, winslash = "/", mustWork = TRUE)
if (identical(parent, annual) || startsWith(parent, paste0(annual, "/")) ||
    any(strsplit(out, "[/\\\\]")[[1L]] == ".." & !file.exists(out) & !dir.exists(dirname(out))))
  stop("Choose a separate output directory outside annual-gls using an absolute path.")
checkpoint <- file.path(annual, "checkpoint")
csvs <- file.path(annual, c("neighbor-effects.csv", "smoothed-theta.csv"))
if (!dir.exists(checkpoint) || !all(file.exists(csvs)))
  stop("Supply the original annual-gls directory with checkpoint, neighbor-effects.csv and smoothed-theta.csv.")
# Validate the anchor files and the exact order of lagged terms used by B and L.
sha <- function(path) digest::digest(file = path, algo = "sha256")
manifest <- read.csv("SHA256.csv")
anchor <- c("archive/divvy-lag-coefficients.rds",
            "data/divvy-24-od-202511-202610-workdays.zip", "data/october-lag-history.csv")
anchor <- file.path(paper,manifest$source[match(anchor,manifest$path)])
verify_inputs()
panel <- divvy_panel()
times <- panel$clock[panel$weekday]
ids <- panel$edges$Edge
pairs <- expand.grid(source = 1:24, target = 1:24, lag = c(1L,2L,3L,4L,8L,56L))
pairs <- pairs[pairs$source == pairs$target | panel$A[cbind(pairs$target, pairs$source)] == 1, ]
neighbors <- read.csv(csvs[1L])
reference <- read.csv(csvs[2L])
frozen <- readRDS(anchor[1L])
terms <- which(pairs$target == 1L & pairs$lag == 1L)
key <- function(x) paste(x$timestamp, x$source, x$target, x$lag)
stopifnot(nrow(neighbors) == 636L, nrow(pairs) == 636L,
          identical(ids[pairs$source], neighbors$source),
          identical(ids[pairs$target], neighbors$target), all(pairs$lag == neighbors$lag),
          all(c("mean_theta", "retained") %in% names(neighbors)),
          nrow(frozen) == 10400L, all(frozen$target == "e01"), all(frozen$lag == 1L),
          setequal(frozen$source, neighbors$source[terms]), !anyDuplicated(key(frozen)),
          identical(sort(unique(frozen$timestamp)), times),
          nrow(reference) == 3L * length(times), !anyDuplicated(key(reference)))
matched <- match(key(reference), key(frozen))
cols <- c("mean_theta", "lower", "upper")
stopifnot(!anyNA(matched),
          max(abs(as.matrix(reference[cols]) - as.matrix(frozen[matched, cols]))) < 1e-10)

cfg <- list(n_iter = 50000L, burn_mcmc = 25000L, thin = 1L, n_chains = 10L)
n <- cfg$n_iter - cfg$burn_mcmc
dirs <- list.dirs(checkpoint, recursive = FALSE, full.names = TRUE)
store <- dirs[startsWith(basename(dirs), "gls-")]
states <- file.path(checkpoint, sprintf("chain-%04d", seq_len(cfg$n_chains)),
                    sprintf("state-%010d.rds", cfg$n_iter))
if (length(store) != 1L || !all(file.exists(states)))
  stop("Expected one gls-* draw directory and ten final state-0000050000.rds files.")
chains <- lapply(seq_along(states), function(i) {
  z <- readRDS(states[i])
  ch <- z$result[c("chain_id", "draw_chunks")]
  ix <- ch$draw_chunks
  stopifnot(identical(ch$chain_id, i), z$iteration == cfg$n_iter, ix$n_saved == n,
            sum(ix$sizes) == n, all(ix$sizes > 0), length(ix$files) == length(ix$sizes),
            all(gsub("\\\\", "/", ix$files) ==
                  sprintf("chain-%04d/chunk-%08d.rds", i, seq_along(ix$files))))
  # Portable read when the archive was copied between operating systems.
  ch$draw_chunks$files <- gsub("\\\\", "/", ix$files)
  ch
})
fit <- list(chains = chains, draw_store = list(path = store), control = cfg)

# Reproduce the plotted 45 draws per chain before computing new summaries.
# Also match all 636 means from the historical projection table against the
# same selected draws, independently checking the coefficient dictionary.
take <- unlist(lapply(seq_along(chains), function(i)
  (i - 1L) * n + round(seq(1, n, length.out = 45L))))
z <- bdynets:::.gls_read_disk_draws(chains, store, cfg, take,
                                  c("B", "L", "beta_path", "theta_average"))
all_error <- max(abs(colMeans(z$theta_average) - neighbors$mean_theta))
stopifnot(all_error < 1e-10, ncol(z$B) == 636L, dim(z$L)[3L] == 1L,
          dim(z$beta_path)[2L] == length(times), dim(z$beta_path)[3L] == 1L)
historical_check <- do.call(rbind, lapply(terms, function(j) {
  ref <- frozen[frozen$source == neighbors$source[j], ]
  ref <- ref[match(times, ref$timestamp), ]
  theta <- z$B[, j] + z$L[, j, 1L] * z$beta_path[, , 1L]
  limits <- apply(theta, 2L, quantile, probs = c(.025, .975), names = FALSE)
  delta <- c(max(abs(colMeans(theta) - ref$mean_theta)),
             max(abs(limits[1L, ] - ref$lower)), max(abs(limits[2L, ] - ref$upper)))
  stopifnot(all(delta < 1e-10), all(neighbors$retained[j] == ref$retained),
            max(abs(rowMeans(theta) - z$theta_average[, j])) < 1e-7)
  data.frame(source = neighbors$source[j], target = "e01", lag_hours = 3L,
             draws = length(take), slots = length(times), max_mean_error = delta[1L],
             max_lower_error = delta[2L], max_upper_error = delta[3L],
             max_all_636_mean_error = all_error)
}))
rm(z)
message("Legacy 450-draw check passed. Reading retained draws for split-chain comparisons.")

# The full-history pass retains only seven scalar series in memory.
clark <- terms[pairs$source[terms] == 7L]
fairbanks <- terms[pairs$source[terms] == 2L]
winter <- substr(times, 6, 7) %in% c("12", "01", "02")
summer <- substr(times, 6, 7) %in% c("06", "07", "08")
measures <- c("network_rms", "tau", "discount", "Clark_minus_Fairbanks_DJF",
              "Clark_minus_Fairbanks_JJA", "Clark_minus_Fairbanks_DJF_minus_JJA",
              "Clark_minus_Fairbanks_reversal")
traces <- array(NA_real_, c(n, length(chains), length(measures)),
                dimnames = list(NULL, NULL, measures))
for (i in seq_along(chains)) {
  ch <- chains[[i]]
  ends <- c(0L, cumsum(ch$draw_chunks$sizes))
  step <- max(1L, 500L %/% max(ch$draw_chunks$sizes))
  for (a in seq.int(1L, length(ends) - 1L, by = step)) {
    rows <- seq.int(ends[a] + 1L, ends[min(a + step, length(ends))])
    z <- bdynets:::.gls_read_disk_draws(list(ch), store, cfg, rows,
                 c("B", "L", "beta_path", "tau", "network_rms", "discount"))
    gap <- function(slots) {
      f <- rowMeans(z$beta_path[, slots, 1L, drop = FALSE])
      (z$B[, clark] + z$L[, clark, 1L] * f) - (z$B[, fairbanks] + z$L[, fairbanks, 1L] * f)
    }
    w <- gap(winter)
    s <- gap(summer)
    traces[rows, i, ] <- cbind(z$network_rms, z$tau, z$discount, w, s, w - s, w > 0 & s < 0)
  }
  message("Read chain ", i, " of ", length(chains))
}
stopifnot(all(is.finite(traces)))
segments <- list(full = seq_len(n), first = seq_len(n %/% 2L), last = seq.int(n %/% 2L + 1L, n))
bind <- function(v) do.call(rbind, unname(v))
trace_segments <- bind(lapply(seq_along(chains), function(i) {
  bind(lapply(names(segments), function(h) {
    bind(lapply(measures, function(q) {
      x <- traces[segments[[h]], i, q]
      lim <- quantile(x, c(.025, .5, .975), names = FALSE)
      data.frame(chain = i, segment = h, quantity = q, draws = length(x),
                 mean = mean(x), sd = sd(x), lower = lim[1], median = lim[2],
                 upper = lim[3], changes = sum(diff(x) != 0))
    }))
  }))
}))
diagnostics <- bind(lapply(measures, function(q) {
  x <- traces[, , q]
  constant <- all(x == x[1L])
  data.frame(quantity = q, mean = mean(x), constant = constant,
             rhat = if (constant) NA_real_ else posterior::rhat(x),
             ess_bulk = if (constant) NA_real_ else posterior::ess_bulk(x),
             ess_tail = if (constant) NA_real_ else posterior::ess_tail(x))
}))

message("Computing annual summaries for all incoming routes. This reads the archive again.")
summary_tables <- annual_summary(fit, pairs, times, static = FALSE)
check <- merge(subset(trace_segments, segment == "full"), summary_tables$by_chain,
               by = c("chain", "quantity"))
stopifnot(nrow(check) == 4L * length(chains), max(abs(check$mean.x - check$mean.y)) < 1e-10)
files <- c(anchor, csvs, states, "scripts/annual.R", "scripts/design.R", "replay.R")
inputs <- data.frame(file = files, sha256 = unname(vapply(files, sha, "")))
tables <- c(summary_tables, list(historical_check = historical_check, trace_segments = trace_segments,
                                 diagnostics = diagnostics, inputs = inputs))
if (!dir.exists(out)) stopifnot(dir.create(out, recursive = TRUE))
stopifnot(!length(list.files(out, all.files = TRUE, no.. = TRUE)))
for (nm in names(tables)) {
  target <- file.path(out, paste0(nm, ".csv"))
  bdynets::bdynets_atomic_write(target, function(f) write.csv(tables[[nm]], f, row.names = FALSE))
  stopifnot(nrow(read.csv(target)) == nrow(tables[[nm]]))
}
bdynets::bdynets_atomic_write(file.path(out, "session.txt"), function(f)
  writeLines(c("Historical annual GLS replay, no refitting.", capture.output(sessionInfo())), f))
message("Read-only annual replay completed. Inspect chain differences before interpreting pooled estimates.")
