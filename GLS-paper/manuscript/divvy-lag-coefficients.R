# Rebuild the small plotting table from the annual run without refitting.
# Run in a new output directory. Pass the annual-gls directory.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args)==1L)
annual <- normalizePath(args[1],mustWork=TRUE)
neighbors <- read.csv(file.path(annual, "neighbor-effects.csv"))
reference <- read.csv(file.path(annual, "smoothed-theta.csv"))
target <- "e01"
terms <- which(neighbors$target == target & neighbors$lag == 1)
stopifnot(setequal(neighbors$source[terms], c("e01","e02","e07","e12","e17")))
times <- reference$timestamp[reference$source == "e07" & reference$target == target & reference$lag == 1]
checkpoint <- file.path(annual, "checkpoint")
directories <- Sys.glob(file.path(checkpoint, "gls-*"))
stopifnot(length(directories) == 1L)
states <- Sys.glob(file.path(checkpoint, "chain-*", "state-0000050000.rds"))
chains <- lapply(states, function(f) readRDS(f)$result[c("chain_id","draw_chunks")])
stopifnot(identical(vapply(chains, "[[", integer(1), "chain_id"), 1:10))
# Match the retrospective analysis: 45 equally spaced retained draws per chain.
per_chain <- 25000L
ids <- unlist(lapply(0:9, function(i) i * per_chain + round(seq(1, per_chain, length.out = 45))))
draws <- bdynets:::.gls_read_disk_draws(chains, directories,
  list(n_iter = 50000L, burn_mcmc = 25000L, thin = 1L), ids,
  c("B", "L", "beta_path", "theta_average"))
paths <- do.call(rbind, lapply(terms, function(j) {
  theta <- matrix(draws$B[,j], nrow = length(ids), ncol = length(times))
  for (k in seq_len(dim(draws$L)[3])) theta <- theta + draws$L[,j,k] * draws$beta_path[,,k]
  stopifnot(max(abs(rowMeans(theta) - draws$theta_average[,j])) < 1e-7)
  limits <- apply(theta, 2, quantile, probs = c(.025, .975), names = FALSE)
  data.frame(timestamp = times, source = neighbors$source[j], target = target,
             lag = 1L, retained = neighbors$retained[j], mean_theta = colMeans(theta),
             lower = limits[1,], upper = limits[2,])
}))
key <- function(d) paste(d$timestamp,d$source,d$target,d$lag)
matched <- match(key(reference),key(paths))
fields <- c("mean_theta","lower","upper")
stopifnot(!anyNA(matched), max(abs(as.matrix(reference[fields]) -
  as.matrix(paths[matched,fields]))) < 1e-10)
saveRDS(paths, "divvy-lag-coefficients.rds", version = 2)
