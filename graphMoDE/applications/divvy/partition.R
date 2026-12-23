# Descriptive comparisons for a fixed training partition. The test-week
# peer estimate uses other stations' observed counts in that same test hour.
# These are retrospective errors in trips per station-hour, not forecasts.
assess_partition <- function(Ytrain, Ytest, z) {
    stopifnot(is.matrix(Ytrain), is.matrix(Ytest),
              identical(dim(Ytrain), dim(Ytest)), nrow(Ytrain) > 1L,
              ncol(Ytrain) > 0L, length(z) == nrow(Ytrain), !anyNA(z))
    if (!is.null(rownames(Ytrain)) && !is.null(rownames(Ytest)))
        stopifnot(identical(rownames(Ytrain), rownames(Ytest)))
    group <- match(z, unique(z))
    size <- tabulate(group)[group]
    single <- size == 1L

    assess_week <- function(Y) {
        stopifnot(is.numeric(Y), all(is.finite(Y)), all(Y >= 0))
        totals <- rowsum(Y, group, reorder=FALSE)[group, , drop=FALSE]
        peer <- (totals - Y) / pmax(1, size - 1L)
        if (any(single)) {
            # A singleton has no in-group peers, so use all other stations.
            peer[single, ] <- -sweep(Y[single, , drop=FALSE], 2L,
                                     colSums(Y), "-") / (nrow(Y) - 1L)
        }
        err <- Y - peer
        # Group-hour means include each station's own observation. Splitting
        # groups can lower this residual deviance by construction. Interpret
        # it together with group sizes and the leave-one-station-out errors.
        positive <- Y > 0
        deviance <- function(mu) {
            delta <- mu - Y
            delta[positive] <- delta[positive] +
                Y[positive] * log(Y[positive] / mu[positive])
            2 * sum(delta)
        }
        global <- deviance(matrix(colMeans(Y), nrow(Y), ncol(Y), byrow=TRUE))
        ratio <- if (global > 0) deviance(totals / size) / global else NA_real_
        list(mae=mean(abs(err)), rmse=sqrt(mean(err^2)), ratio=ratio)
    }
    train <- assess_week(Ytrain)
    test <- assess_week(Ytest)
    c(test_peer_mae=test$mae, test_peer_rmse=test$rmse,
      singleton_fraction=mean(single), test_deviance_ratio=test$ratio,
      train_deviance_ratio=train$ratio, train_peer_mae=train$mae,
      train_peer_rmse=train$rmse)
}

# Hubert-Arabie adjusted Rand index. Identical partitions consisting entirely
# of one class or entirely of singleton classes have agreement one by convention.
ari <- function(z1, z2) {
    n <- length(z1)
    stopifnot(n > 0L, n == length(z2), !anyNA(z1), !anyNA(z2))
    if (n == 1L) return(1)
    tab <- table(match(z1, unique(z1)), match(z2, unique(z2)))
    pairs <- function(x) sum(choose(x, 2L))
    a <- pairs(rowSums(tab))
    b <- pairs(colSums(tab))
    expected <- a * b / choose(n, 2L)
    denominator <- (a + b) / 2 - expected
    if (denominator == 0) return(1)
    (pairs(tab) - expected) / denominator
}

# Run self-checks only when called as Rscript --vanilla partition.R.
if (sys.nframe() == 0L && !interactive()) local({
    z <- c(3, 3, 9)
    y <- cbind(c(2, 4, 8), 0)
    score <- assess_partition(2*y, y, z)
    # First hour peer estimates are 4, 2 and 3. The second hour is all zero.
    stopifnot(identical(score, assess_partition(2*y, y, c(8, 8, 1))),
              score["test_peer_mae"] == 9/6, score["test_peer_rmse"] == sqrt(33/6),
              score["train_peer_mae"] == 3, score["singleton_fraction"] == 1/3,
              score["test_deviance_ratio"] == score["train_deviance_ratio"],
              assess_partition(y, y, rep(1, 3))["test_deviance_ratio"] == 1,
              assess_partition(y, y, 1:3)["test_deviance_ratio"] == 0,
              is.na(assess_partition(y, y*0, z)["test_deviance_ratio"]))
    a <- c(1, 1, 2, 2)
    b <- c(3, 4, 3, 4)
    stopifnot(ari(a, 3-a) == 1, abs(ari(a,b) + 0.5) < 1e-12,
              ari(a,b) == ari(3-a,7-b), ari(1:4,4:1) == 1,
              ari(rep(1,4), rep(2,4)) == 1, ari(a,1:4) == 0)
    cat("Partition checks passed.\n")
})
