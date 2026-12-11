# One synthetic city in local kilometres. No provider data or map are inputs.
.gmde_urban_roads <- function(sites, seed) {
    set.seed(seed)
    east <- which(sites$col < 10L & (sites$col != 5L | sites$row %in% c(3L, 8L)))
    north <- which(sites$row < 10L)
    from <- c(east, north)
    to <- c(east + 1L, north + 10L)
    x <- sites$x_km[from]
    y <- sites$y_km[from]
    dx <- sites$x_km[to] - x
    dy <- sites$y_km[to] - y
    bridge <- dx == 1 & sites$col[from] == 5L
    bent <- runif(length(from)) < 0.55 & !bridge
    offset <- numeric(length(from))
    offset[bent] <- sample(c(-1, 1), sum(bent), replace = TRUE) *
        runif(sum(bent), 0.15, 0.44)
    via_x <- x + dx / 2 - dy * offset
    via_y <- y + dy / 2 + dx * offset
    length_km <- sqrt((via_x - x)^2 + (via_y - y)^2) +
        sqrt((x + dx - via_x)^2 + (y + dy - via_y)^2)
    data.frame(from, to, via_x_km = via_x, via_y_km = via_y, length_km, bridge)
}

.gmde_urban_land_use <- function(sites) {
    # Ten land-use centres, two per group. The allocation uses no road inputs.
    centres <- data.frame(x = c(1.8, 5.0, 8.1, 1.0, 4.4, 8.3, 2.0, 6.0, 8.7, 3.8),
                          y = c(1.4, 1.5, 1.7, 4.5, 4.4, 4.9, 7.2, 7.4, 8.8, 9.1),
                          group = c(1L, 3L, 2L, 4L, 5L, 1L, 2L, 4L, 5L, 3L))
    d2 <- outer(sites$x_km, centres$x, "-")^2 + outer(sites$y_km, centres$y, "-")^2
    zone <- max.col(-d2, ties.method = "first")
    repeat {
        sizes <- tabulate(zone, nrow(centres))
        if (all(sizes == 10L)) break
        donors <- which(sizes[zone] > 10L)
        receivers <- which(sizes < 10L)
        extra <- d2[donors, receivers, drop = FALSE] - d2[cbind(donors, zone[donors])]
        move <- arrayInd(which.min(extra), dim(extra))
        zone[donors[move[1L]]] <- receivers[move[2L]]
    }
    centres$group[zone]
}

.gmde_urban_daily_means <- function(mean_count) {
    hour <- 0:23
    pulse <- function(centre, width) {
        distance <- abs((hour - centre + 12) %% 24 - 12)
        exp(-0.5 * (distance / width)^2)
    }
    shape <- rbind(
        0.58 + 0.60 * pulse(6, 2.1) + 1.05 * pulse(21, 2.8),
        0.48 + 1.48 * pulse(13, 3.5),
        0.65 + 1.24 * pulse(8, 1.3) + 1.12 * pulse(18, 1.5),
        rep(1, 24),
        0.51 + 0.49 * pulse(14, 2.6) + 1.07 * pulse(19.5, 2.1)
    )
    mean_count * shape / rowMeans(shape)
}

gmde_urban_population <- function(cfg) {
    sites <- expand.grid(col = 1:10, row = 1:10, KEEP.OUT.ATTRS = FALSE)
    sites <- data.frame(site_id = seq_len(nrow(sites)), sites,
                        x_km = sites$col - 0.5, y_km = sites$row - 0.5)
    roads <- .gmde_urban_roads(sites, cfg$seeds$roads)
    group <- .gmde_urban_land_use(sites)
    sizes <- tabulate(group, 5L)
    daily <- .gmde_urban_daily_means(cfg$mean_count)
    set.seed(cfg$seeds$fine_weights)
    weights <- matrix(rlnorm(10000L, 0, cfg$fine_log_sd), nrow = 100L)
    weights <- sweep(weights, 2L, colSums(weights), "/")
    local <- expand.grid(col = 0:9, row = 0:9, KEEP.OUT.ATTRS = FALSE)
    parent <- rep(sites$site_id, each = 100L)
    col <- 10L * (sites$col[parent] - 1L) + rep(local$col, 100L)
    row <- 10L * (sites$row[parent] - 1L) + rep(local$row, 100L)
    fine <- data.frame(fine_id = 1L + col + 100L * row, site_id = parent,
                       x_km = (col + 0.5) / 10, y_km = (row + 0.5) / 10)

    times <- seq.int(1L - cfg$warmup_hours, cfg$observed_hours)
    hours <- (times - 1L) %% 24L
    previous_hour <- (hours[1L] - 1L) %% 24L
    previous <- daily[, previous_hour + 1L]
    set.seed(cfg$seeds$innovations)
    noise <- matrix(rnorm(5L * length(times), -cfg$innovation_sd^2 / 2,
                          cfg$innovation_sd), nrow = 5L)
    set.seed(cfg$seeds$counts)
    counts <- matrix(0L, nrow = 100L, ncol = length(times))
    sparse <- vector("list", cfg$observed_hours)
    rates <- matrix(0, nrow = 5L, ncol = length(times))
    for (j in seq_along(times)) {
        hour <- hours[j]
        log_deviation <- log((previous + 1) / (daily[, previous_hour + 1L] + 1))
        rates[, j] <- daily[, hour + 1L] * exp(cfg$persistence * log_deviation + noise[, j])
        y <- rpois(length(parent), as.vector(weights) * rates[group[parent], j])
        counts[, j] <- as.integer(colSums(matrix(y, nrow = 100L)))
        previous <- as.numeric(rowsum(counts[, j], group)) / sizes
        previous_hour <- hour
        if (times[j] > 0L) {
            pos <- which(y > 0L)
            sparse[[times[j]]] <- data.frame(t = times[j], fine_id = fine$fine_id[pos],
                                              count = y[pos])
        }
    }
    keep <- times > 0L
    history <- times <= 0L & times > -cfg$history_hours
    list(sites = sites, roads = roads, fine = fine, group = group, daily = daily,
         Y = counts[, keep, drop = FALSE], history = counts[, history, drop = FALSE],
         fine_positive = do.call(rbind, sparse), rates = rates[, keep, drop = FALSE])
}
