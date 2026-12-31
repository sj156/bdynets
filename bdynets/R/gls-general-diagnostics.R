# Rank diagnostics need complete scalar traces, but never the full set of
# draw-by-pair matrices at once. For small fits retain the direct path.
.gls_general_statistics <- function(fit, cfg, screen = FALSE, pair_bytes = 32 * 1024^2) {
  if (is.null(fit$draw_store)) {
    return(list(diagnostics = basic_convergence(fit, fit$signal, cfg),
                screen = if (screen) gls_screen(fit)))
  }
  fields <- c("discount", "tau", "network_rms", "alpha", "gamma")
  if (identical(fit$control$baseline_pooling, "adaptive"))
    fields <- c(fields, "baseline_center", "baseline_global_scale")
  if (identical(fit$control$affinity_model, "graph_laplace")) fields <- c(fields, "chi")
  if (!is.null(fit$control$nb_size_prior)) fields <- c(fields, "nb_size")
  chains <- .gls_general_chain_ids(fit)
  pair_fields <- c("B", "amplitude", "theta_average")
  p <- nrow(fit$pairs)
  n <- length(chains)
  bytes <- 8 * n * p * length(pair_fields)
  visit <- pair_batches <- NULL
  if (bytes <= pair_bytes) {
    fields <- c(fields, pair_fields)
  } else {
    # Decode/check each original RDS only once. The scratch file holds
    # three column-major matrices per chunk, including short final chunks.
    path <- tempfile("gls-traces-")
    con <- file(path, "wb")
    on.exit({
      if (!is.null(con)) close(con)
      unlink(path)
    }, add = TRUE)
    if (screen) {
      cutoff <- if (is.null(fit$control$c_A)) fit$control$pip_cutoff else fit$control$c_A
      sums <- .gls_screen_sums(fit$pairs, fit$control$delta_A, cutoff)
    }
    visit <- function(draws, size) {
      if (screen) sums$update(draws, size)
      for (field in pair_fields) {
        x <- draws[[field]]
        if (!is.matrix(x) || !is.numeric(x) || nrow(x) != size || ncol(x) != p)
          stop("Invalid GLS pair draws for ", field, ".", call. = FALSE)
        writeBin(as.double(x), con)
      }
    }
  }

  view <- .gls_read_disk_draws(fit$chains, .gls_draw_store_path(fit, NULL),
                               fit$control, seq_along(chains), fields, visit)
  view$chain_id <- chains
  view$pairs <- fit$pairs
  view$control <- fit$control
  if (!is.null(visit)) {
    close(con)
    con <- NULL
    if (file.size(path) != bytes) stop("Incomplete GLS trace file.", call. = FALSE)
    con <- file(path, "rb")
    sizes <- unlist(lapply(fit$chains, function(x) x$draw_chunks$sizes), use.names = FALSE)
    starts <- cumsum(sizes) - sizes
    width <- max(1, floor(pair_bytes / (8 * n)))
    pair_batches <- function(field, consume) {
      base <- 8 * p * (starts * as.double(length(pair_fields)) +
                         sizes * (match(field, pair_fields) - 1))
      for (first in seq.int(1, p, by = width)) {
        columns <- seq.int(first, min(p, first + width - 1))
        block <- matrix(NA_real_, n, length(columns))
        for (i in seq_along(sizes)) {
          seek(con, base[i] + 8 * sizes[i] * (first - 1), origin = "start")
          count <- sizes[i] * length(columns)
          x <- readBin(con, "double", n = count)
          if (length(x) != count) stop("Incomplete GLS trace block.", call. = FALSE)
          block[starts[i] + seq_len(sizes[i]), ] <- x
        }
        consume(block, columns)
        rm(block)
      }
    }
  }
  diagnostics <- basic_convergence(view, fit$signal, cfg, pair_batches)
  selection <- if (screen) {
    if (is.null(visit)) {
      fit$amplitude <- view$amplitude
      gls_screen(fit)
    } else sums$result()
  }
  list(diagnostics = diagnostics, screen = selection)
}
