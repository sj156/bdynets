# Summarize paired draws of theta_bar + L * beta(t), without loading the
# posterior histories of the other 573 coefficients into memory.
selected_draws <- function(fit, ids, n_time, dynamic) {
  n <- as.integer((fit$control$n_iter - fit$control$burn_mcmc) %/% fit$control$thin)
  n_chain <- fit$control$n_chains
  stopifnot(length(fit$chains) == n_chain)
  out <- list(bar = matrix(NA_real_, n*n_chain, length(ids)))
  if (dynamic) {
    out$loading <- out$bar
    out$state <- matrix(NA_real_, n*n_chain, n_time)
  }
  for (i in seq_len(n_chain)) {
    chain <- fit$chains[[i]]
    index <- chain$draw_chunks
    stopifnot(chain$chain_id == i, index$n_saved == n, sum(index$sizes) == n,
              length(index$files) == length(index$sizes), length(index$hashes) == length(index$sizes))
    rows_read <- 0L
    for (j in seq_along(index$files)) {
      path <- file.path(fit$draw_store$path, index$files[j])
      stopifnot(identical(unname(tools::md5sum(path)), index$hashes[j]))
      chunk <- readRDS(path)
      stopifnot(chunk$chain_id == i, chunk$first_draw == rows_read + 1L,
        chunk$last_draw == rows_read + index$sizes[j],
        chunk$iteration == fit$control$burn_mcmc + chunk$last_draw * fit$control$thin)
      rows <- (i-1L)*n + seq.int(chunk$first_draw, chunk$last_draw)
      out$bar[rows, ] <- chunk$draws$theta_bar[, ids, drop = FALSE]
      if (dynamic) {
        stopifnot(dim(chunk$draws$beta_path)[2L] == n_time + 1L,
                  dim(chunk$draws$beta_path)[3L] == 1L)
        out$loading[rows, ] <- chunk$draws$L[, ids, 1L, drop = FALSE]
        # The first stored state is beta(0), preceding training row one.
        out$state[rows, ] <- chunk$draws$beta_path[, -1L, 1L, drop = FALSE]
      }
      rows_read <- chunk$last_draw
    }
  }
  stopifnot(all(vapply(out, function(x) all(is.finite(x)), logical(1))))
  out
}

trajectory_table <- function(input, dynamic_fit, static_fit, lasso, checksum) {
  tr <- input$split$train
  pairs <- input$pairs
  classes <- c("one-hop", "two-hop", "far/unreachable")
  active <- rowSums(input$truth_theta[, tr, drop = FALSE]^2) > 0
  # Selection is fixed by the generating support and original pair order.
  ids <- vapply(classes, function(group) which(pairs$pair_class == group & active)[1L], integer(1))
  stopifnot(input$case_id == "mixed_dynamic", input$signal == .1, identical(tr, 1:1200),
            !anyNA(ids), all(pairs$target[ids] != pairs$source[ids]),
            dynamic_fit$temporal_rank == 1L, static_fit$temporal_rank == 0L,
            all(vapply(list(dynamic_fit, static_fit, lasso), function(fit)
              identical(checksum, fit$input_md5) && identical(fit$pairs, pairs), logical(1))))
  ds <- selected_draws(dynamic_fit, ids, length(tr), TRUE)
  ss <- selected_draws(static_fit, ids, length(tr), FALSE)
  do.call(rbind, lapply(seq_along(ids), function(j) {
    p <- ids[j]
    draw <- ds$bar[,j] + ds$loading[,j] * ds$state
    bounds <- apply(draw, 2L, quantile, probs = c(.05,.95), names = FALSE, type = 7L)
    data.frame(pair_class = classes[j], pair_row = unname(p), source = pairs$source[p],
      target = pairs$target[p], hop = pairs$hop[p], time = tr, truth = input$truth_theta[p,tr],
      dynamic_mean = colMeans(draw), dynamic_q05 = bounds[1L, ], dynamic_q95 = bounds[2L, ],
      static_mean = mean(ss$bar[,j]), lasso = lasso$coefficients[p],
      posterior_draws_dynamic = nrow(ds$bar), posterior_draws_static = nrow(ss$bar))
  }))
}

draw_trajectories <- function(dat) {
  layout(matrix(1:4, ncol = 1L), heights = c(.18,1,1,1))
  par(family = "sans", mar = rep(0,4), oma = c(3.2, .9, .3, .6), mgp = c(2.4,.55,0), las = 1, tcl = -.22,
      xaxs = "i", bty = "l", col.axis = "#333333", cex.axis = .85)
  colours <- c("#262626", "#006C83", "#AD4F15", "#65588A")
  band <- "#C7E3EB"
  plot.new()
  legend("center", horiz = TRUE, bty = "n", cex = .85,
    legend = c("Truth", "Dynamic GLS mean", "90% pointwise interval", "Static GLS mean", "Lasso"),
    col = c(colours[1:2], band, colours[3:4]), lty = c(1,1,1,2,4),
    lwd = c(2,2,8,1.7,1.7), seg.len = 1.8, x.intersp = .45)
  par(mar = c(.65, 4.1, 1.65, .5))
  ylim <- extendrange(range(dat[,c("truth","dynamic_q05","dynamic_q95","static_mean","lasso")]), f=.08)
  labs <- c("One hop", "Two hops", "Far")
  for (j in 1:3) {
    x <- dat[dat$pair_row == unique(dat$pair_row)[j], ]
    plot(range(x$time), ylim, type = "n", xlab = "", ylab = "", xaxt = "n")
    if (j == 3L) axis(1, at = c(1, 300, 600, 900, 1200))
    polygon(c(x$time, rev(x$time)), c(x$dynamic_q05, rev(x$dynamic_q95)), col = band, border = NA)
    abline(h = 0, col = "#A3A3A3", lty = 3, lwd = .8)
    lines(x$time, x$truth, col = colours[1L], lwd = 1.8)
    lines(x$time, x$dynamic_mean, col = colours[2L], lwd = 1.45)
    abline(h = x$static_mean[1L], col = colours[3L], lty = 2, lwd = 1.65)
    abline(h = x$lasso[1L], col = colours[4L], lty = 4, lwd = 1.55)
    heading <- sprintf("%s   |   e%d to e%d", labs[j], x$source[1L], x$target[1L])
    if (j == 3L && is.finite(x$hop[1L])) heading <- paste0(heading, " (", x$hop[1L], " hops)")
    mtext(heading, side = 3, line = .45, adj = 0, font = 2, cex = .9)
  }
  mtext("Training time", side = 1, outer = TRUE, line = 1.3, cex = .93)
  mtext("Total coefficient per standardized lag", side = 2, outer = TRUE, line = -.55, las = 0, cex = .93)
}

save_trajectory_figures <- function(dat, out) {
  png(file.path(out,"trajectories.png"), 1800, 1390, res = 180)
  draw_trajectories(dat)
  invisible(dev.off())
  pdf(file.path(out,"trajectories.pdf"), width = 10, height = 1390/180, useDingbats = FALSE)
  draw_trajectories(dat)
  invisible(dev.off())
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (length(args) != 1L) stop("Rscript plot_trajectories.R <panel-directory>")
  root <- args[1L]
  path <- file.path(root,"inputs","mixed_dynamic.rds")
  read_fit <- function(method) readRDS(file.path(root,"fits","mixed_dynamic",method,"fit.rds"))
  dat <- trajectory_table(readRDS(path), read_fit("dynamic_physical"), read_fit("static_physical"),
                          read_fit("lasso"), unname(tools::md5sum(path)))
  out <- file.path(root,"evaluation")
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  write.csv(dat, file.path(out,"trajectories.csv"), row.names = FALSE)
  save_trajectory_figures(dat, out)
}
