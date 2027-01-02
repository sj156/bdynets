# Use the archived trace reader privately so both studies can run unchanged.
.diagnostic_engine <- local({
  sys.source(file.path(root, "..", "four-models", "diagnostics.R"), envir = environment())
  environment()
})

.diagnostic_files <- function(f) {
  file.path("diagnostics", c("scalars.csv", "discount-joint.csv", "discount-marginal.csv",
                             "discount-chains.csv", "discount-boundary.csv", "lag-terms.csv",
                             "level-path.csv", if (f$control$likelihood == "nb") "nb-index.rds"))
}

# One pass over verified checkpoints. Retain only scalar draws in memory.
# On disk each block contains <=256 columns per checkpoint, in draw order.
.diagnostic_traces <- function(f, chain, paths, terms, levels) {
  streams <- list()
  on.exit(for (con in streams) close(con))
  for (i in seq_along(paths)) streams[[i]] <- file(paths[i], "wb")
  idx <- f$layout$terms
  pars <- list()
  visit <- function(u, size) {
    stopifnot(nrow(u$pars) == size, nrow(u$b) == size, nrow(u$ell) == size,
              ncol(u$ell) == length(idx), nrow(u$beta) == size, nrow(u$level) == size,
              ncol(u$beta) == length(f$train_rows) + 1L, ncol(u$level) == length(f$train_rows))
    pars[[length(pars) + 1L]] <<- u$pars
    # beta[0] precedes the training period. For each draw, the time mean
    # and SD of b + ell * beta are invariant to a joint sign reversal.
    beta <- u$beta[, -1L, drop = FALSE]
    mu <- rowMeans(beta)
    amp <- matrixStats::rowSds(beta)
    for (i in seq_along(terms)) {
      g <- terms[[i]]
      ell <- u$ell[, g, drop = FALSE]
      writeBin(as.double(u$b[, idx[g], drop = FALSE] + ell * mu), streams[[i]])
      writeBin(as.double(abs(ell) * amp), streams[[i]])
    }
    for (i in seq_along(levels))
      writeBin(as.double(u$level[, levels[[i]], drop = FALSE]), streams[[length(terms) + i]])
  }
  bdynets:::.gls_read_disk_draws(list(chain), f$draw_store$path, f$control, ids = NULL, visit = visit)
  do.call(rbind, pars)
}

.discount_tables <- function(small) {
  # Chain zero denotes all chains pooled. Include unused cells in each table.
  occupancy <- function(margin) {
    rbind(data.frame(chain = 0L, bdynets::gls_discount_summary(small, margin = margin)),
          bdynets::gls_discount_summary(small, by_chain = TRUE, margin = margin))
  }
  marginal <- lapply(c("lag", "level"), function(component) {
    x <- occupancy(component)
    names(x)[2L] <- "value"
    data.frame(component = component, x)
  })
  # Compute the fraction with integer counts so that a 50/50 tie is flagged.
  # Use the package's lower band and compare against its pooled warning rule.
  boundary <- do.call(rbind, lapply(marginal, function(m) {
    x <- m[m$chain == 0L, ]
    band <- bdynets:::.agls_lower_band(x$value)
    mass <- sum(x$draws[band]) / sum(x$draws)
    data.frame(component = x$component[1L], lower = min(x$value), base_prior = sum(x$base_prior[band]),
               probability = mass, flagged = mass >= .50)
  }))
  flagged <- bdynets::gls_discount_summary(small, margin = "boundary")
  stopifnot(identical(boundary$component[boundary$flagged], flagged$component))
  chains <- do.call(rbind, lapply(seq_along(small$chains), function(j) {
    p <- small$chains[[j]]$pars
    d <- p[, "discount"]
    l <- p[, "level_discount"]
    data.frame(chain = j, draws = nrow(p), lag_discount = mean(d), level_discount = mean(l),
               lag_switches = sum(diff(d) != 0), level_switches = sum(diff(l) != 0),
               joint_switches = sum(diff(d) != 0 | diff(l) != 0))
  }))
  list(joint = occupancy("joint"), marginal = do.call(rbind, marginal),
       chains = chains, boundary = boundary)
}

.diagnostic_summary <- function(scalars, terms, levels, discounts) {
  extreme <- function(x, fun) if (any(is.finite(x))) fun(x[is.finite(x)]) else NA_real_
  concerns <- function(x) {
    sum(!is.finite(x$Rhat) | !is.finite(x$ESS_bulk) | !is.finite(x$ESS_tail) |
          x$Rhat > 1.01 | x$ESS_bulk < 400 | x$ESS_tail < 200)
  }
  counts <- c(scalars = concerns(scalars), lag_terms = concerns(terms), levels = concerns(levels))
  b <- discounts$boundary
  d <- discounts$chains
  unmoved <- c(lag = min(d$lag_switches), level = min(d$level_switches)) == 0L
  notes <- c(if (any(counts)) paste(names(counts)[counts > 0L], counts[counts > 0L]),
             if (any(unmoved)) paste("no switches in at least one chain for", names(unmoved)[unmoved]),
             if (any(b$flagged)) paste("lower boundary for", b$component[b$flagged]))
  data.frame(max_rhat = extreme(scalars$Rhat, max), min_bulk_ess = extreme(scalars$ESS_bulk, min),
             min_tail_ess = extreme(scalars$ESS_tail, min), lag_discount = mean(d$lag_discount),
             level_discount = mean(d$level_discount), lag_boundary_mass = b$probability[1L],
             level_boundary_mass = b$probability[2L], lag_boundary = b$flagged[1L],
             level_boundary = b$flagged[2L], lag_min_switches = min(d$lag_switches),
             level_min_switches = min(d$level_switches), max_term_rhat = extreme(terms$Rhat, max),
             max_level_rhat = extreme(levels$Rhat, max), mixing_warning = any(counts > 0L) || any(unmoved),
             notes = paste(notes, collapse = ", "))
}

run_diagnostics <- function(f, folder, workers) {
  cf <- f$control
  n <- (cf$n_iter - cf$burn_mcmc) %/% cf$thin
  ch <- length(f$chains)
  stopifnot(!is.null(f$draw_store), ch == cf$n_chains, ch >= 2L, n >= 8L,
            cf$likelihood %in% c("nb", "poisson"), cf$matched %in% c("GLS", "RE-GLS"),
            length(cf$discount_grid) > 1L, length(cf$level_discount) > 1L,
            length(f$layout$terms) == nrow(f$pairs))
  sizes <- unlist(lapply(seq_len(ch), function(j) {
    chain <- f$chains[[j]]
    stopifnot(chain$chain_id == j, chain$draw_chunks$n_saved == n)
    chain$draw_chunks$sizes
  }), use.names = FALSE)
  dest <- file.path(folder, "diagnostics")
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  blocks <- function(x) unname(split(seq_along(x), ceiling(seq_along(x) / 128L)))
  terms <- blocks(f$layout$terms)
  levels <- blocks(f$train_rows)
  widths <- c(2L * lengths(terms), lengths(levels))
  paths <- matrix(file.path(dest, sprintf("scratch-%04d.bin", seq_len(ch * length(widths)))), ncol = ch)
  on.exit(unlink(paths))
  engine <- .diagnostic_engine
  draws <- engine$.study_map(seq_len(ch), workers, function(j) {
    .diagnostic_traces(f, f$chains[[j]], paths[, j], terms, levels)
  })
  small <- f
  small$draw_store <- NULL
  small$chains <- lapply(draws, function(p) list(pars = p))
  scalars <- bdynets::gls_diagnostics(small)
  discounts <- .discount_tables(small)
  write_table <- function(x, name) utils::write.csv(x, file.path(dest, name), row.names = FALSE)
  write_table(scalars, "scalars.csv")
  write_table(discounts$joint, "discount-joint.csv")
  write_table(discounts$marginal, "discount-marginal.csv")
  write_table(discounts$chains, "discount-chains.csv")
  write_table(discounts$boundary, "discount-boundary.csv")
  if (cf$likelihood == "nb") {
    ids <- seq_len(n * ch)
    size <- unlist(lapply(draws, function(p) p[, "nb_size"]), use.names = FALSE)
    stopifnot(length(size) == length(ids), all(is.finite(size)), all(size > 0))
    saveRDS(list(ids = ids, size = size, hash = engine$.study_nb_hash(f, ids, size)),
            file.path(dest, "nb-index.rds"))
  }

  # Exact rank diagnostics across all chains in batches of at most 32 traces.
  stats <- engine$.study_map(seq_along(widths), workers, function(i) {
    out <- engine$.study_trace_reader(paths[i, ], widths[i], sizes, n, ch, function(get) {
      z <- t(vapply(seq_len(widths[i]), function(k) {
        x <- get(k)
        c(mean(x), stats::sd(c(x)), engine$.study_diagnostic(x))
      }, numeric(5L)))
      colnames(z) <- c("mean", "sd", "Rhat", "ESS_bulk", "ESS_tail")
      if (i <= length(terms)) {
        g <- terms[[i]]
        data.frame(f$pairs[rep(g, 2L), ], kind = rep(c("average", "variation"), each = length(g)), z)
      } else {
        data.frame(train_row = f$train_rows[levels[[i - length(terms)]]], z)
      }
    })
    unlink(paths[i, ])
    out
  })
  lag <- do.call(rbind, stats[seq_along(terms)])
  lag <- lag[order(lag$pair_id, lag$kind), ]
  level <- do.call(rbind, stats[-seq_along(terms)])
  write_table(lag, "lag-terms.csv")
  write_table(level, "level-path.csv")
  .diagnostic_summary(scalars, lag, level, discounts)
}
