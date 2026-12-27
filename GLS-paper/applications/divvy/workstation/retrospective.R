# Annual retrospective summaries, conditional on all workday observations.
divvy_case_study <- function(fit, pairs, edges, times, counts, budget, groups) {
  chain <- bdynets:::.gls_general_chain_ids(fit)
  take <- unlist(lapply(split(seq_along(chain), chain), function(idx) {
    idx[round(seq(1, length(idx), length.out = min(length(idx), budget %/% 10L)))]
  }), use.names = FALSE)
  draws <- bdynets:::.gls_general_draw_fields(fit, take,
    c("B", "L", "beta_path", "theta_average", "amplitude"))
  route <- paste(edges$origin_display_name, edges$destination_display_name, sep = " → ")
  interval <- function(x, p) apply(x, 2, quantile, probs = p, names = FALSE)
  neighbors <- data.frame(source = edges$Edge[pairs$source], target = edges$Edge[pairs$target],
    source_route = route[pairs$source], target_route = route[pairs$target], lag = pairs$lag,
    mean_theta = colMeans(draws$theta_average), lower = interval(draws$theta_average, .025),
    upper = interval(draws$theta_average, .975), rms_theta = colMeans(draws$amplitude),
    prob_positive_average = colMeans(draws$theta_average > 0))
  if (identical(fit$control$selection, "amplitude")) {
    screen <- bdynets::gls_screen(fit)
    neighbors$exceedance_probability <- screen$exceedance_probability
    neighbors$retained <- screen$selected
  } else {
    # Compare DSS solutions by their reconstruction of the smoothed network
    # contribution. All tuning here is descriptive and confined to this fit.
    cfg <- fit$control
    cfg$dss_max_draws <- min(budget, cfg$dss_max_draws)
    path <- bdynets:::run_general_dss(fit,fit$X,fit$covariates,fit$X,fit$covariates,
      counts,integer(),0,cfg,path_only=TRUE)
    D <- path$multipliers
    loss <- numeric(ncol(D))
    energy <- 0
    evaluate <- unique(round(seq(1,length(take),length.out=min(40,length(take)))))
    for (j in unique(pairs$target)) {
      ix <- which(pairs$target==j)
      for (s in evaluate) {
        beta <- matrix(draws$beta_path[s,,],nrow=nrow(counts))
        loading <- matrix(draws$L[s,ix,],nrow=length(ix))
        U <- sweep(beta %*% t(loading),2,draws$B[s,ix],"+") * fit$X[,pairs$predictor[ix],drop=FALSE]
        energy <- energy + sum(rowSums(U)^2)
        loss <- loss + colSums((U %*% (1-D[ix,,drop=FALSE]))^2)
      }
    }
    path$path$relative_squared_error <- loss/max(energy,.Machine$double.eps)
    eligible <- which(path$path$relative_squared_error <= .05)
    best <- eligible[which.min(path$path$n_selected[eligible])]
    path$path$chosen <- seq_len(ncol(D))==best
    write.csv(path$path,"projection-path.csv",row.names=FALSE)
    neighbors$multiplier <- D[,best]
    neighbors$retained <- D[,best]>cfg$dss_zero_tolerance
  }
  write.csv(aggregate(cbind(candidate=rep(1L,nrow(neighbors)), retained=as.integer(neighbors$retained)),
                      list(lag=neighbors$lag),sum),"support-by-lag.csv",row.names=FALSE)
  write.csv(neighbors, "neighbor-effects.csv", row.names = FALSE)
  # Select the busiest target using training counts. Show its three strongest
  # distinct incoming OD series, each at its highest posterior RMS lag.
  target <- which.max(colSums(counts))
  ii <- which(pairs$target == target & pairs$source != target)
  ii <- ii[order(neighbors$rms_theta[ii], decreasing = TRUE)]
  ii <- head(ii[!duplicated(pairs$source[ii])], 3)
  stopifnot(length(ii) > 0L)
  # Repeat the focal ranking within each chain to expose sensitivity to initialization.
  focal <- which(pairs$target==target & pairs$source!=target)
  by_chain <- lapply(split(seq_along(take),chain[take]),function(ss) {
    rms <- colMeans(draws$amplitude[ss,focal,drop=FALSE])
    order_i <- focal[order(rms,decreasing=TRUE)]
    order_i <- head(order_i[!duplicated(pairs$source[order_i])],3)
    data.frame(chain=chain[take[ss[1]]],neighbors[order_i,c("source","target","lag","retained")])
  })
  write.csv(do.call(rbind,by_chain),"neighbor-ranks-by-chain.csv",row.names=FALSE)
  heat <- aggregate(rowSums(counts),list(month=substr(times,1,7),slot=substr(times,12,16)),mean)
  g <- ggplot2::ggplot(heat,ggplot2::aes(month,slot,fill=x)) + ggplot2::geom_tile() +
    ggplot2::scale_fill_viridis_c(name="Mean departures") + ggplot2::theme_minimal() +
    ggplot2::labs(x=NULL,y="Three-hour slot",title="Demand across the 24 Divvy routes")
  ggplot2::ggsave("seasonal-demand.pdf",g,width=9,height=3.6)
  map <- function(index,label) {
    edge <- edges[unique(index),]
    from <- groups[match(edge$origin_node_idx,groups$node_id),]
    to <- groups[match(edge$destination_node_idx,groups$node_id),]
    data.frame(view=rep(label,nrow(edge)),x=from$longitude,y=from$latitude,
               xend=to$longitude,yend=to$latitude)
  }
  maps <- rbind(map(pairs$source[focal],"Candidate incoming routes"),
                map(pairs$source[focal[neighbors$retained[focal]]],"Retained incoming routes"))
  target_map <- rbind(map(target,"Candidate incoming routes"),map(target,"Retained incoming routes"))
  g <- ggplot2::ggplot(maps,ggplot2::aes(x,y,xend=xend,yend=yend)) +
    ggplot2::geom_segment(colour="#297c81",arrow=grid::arrow(length=grid::unit(2,"mm"))) +
    ggplot2::geom_segment(data=target_map,colour="#a24823",linewidth=1.2,
                          arrow=grid::arrow(length=grid::unit(3,"mm"))) +
    ggplot2::facet_wrap(~view) + ggplot2::coord_quickmap() + ggplot2::theme_minimal() +
    ggplot2::labs(x="Longitude",y="Latitude",subtitle=paste("Focal route (orange):",route[target]))
  ggplot2::ggsave("neighbor-map.pdf",g,width=8,height=4,device=grDevices::cairo_pdf)
  paths <- lapply(ii, function(i) {
    theta <- matrix(draws$B[,i], length(take), length(times))
    for (k in seq_len(dim(draws$L)[3]))
      theta <- theta + draws$L[,i,k] * draws$beta_path[,,k]
    stopifnot(max(abs(rowMeans(theta) - draws$theta_average[,i])) < 1e-7)
    data.frame(timestamp = times, source = neighbors$source[i], target = neighbors$target[i],
      lag = pairs$lag[i], mean_theta = colMeans(theta), lower = interval(theta,.025),
      upper = interval(theta,.975))
  })
  paths <- do.call(rbind, paths)
  write.csv(paths, "smoothed-theta.csv", row.names = FALSE)
  paths$time <- as.POSIXct(paths$timestamp, tz = "UTC")
  paths$panel <- paste(paths$source, "to", paths$target, "| lag", paths$lag)
  g <- ggplot2::ggplot(paths, ggplot2::aes(time, mean_theta)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey65") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), fill = "#98ced0") +
    ggplot2::geom_line(colour = "#154e5b") + ggplot2::facet_grid(panel ~ .) +
    ggplot2::labs(x = NULL, y = "Smoothed lag coefficient", subtitle = route[target],
      caption = "November 2025–October 2026 workdays. Bands are pointwise 95% posterior intervals.") +
    ggplot2::theme_minimal()
  ggplot2::ggsave("smoothed-theta.pdf", g, width = 8, height = 5.5, device=grDevices::cairo_pdf)
}
