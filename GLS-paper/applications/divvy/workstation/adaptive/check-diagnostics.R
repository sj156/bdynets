# Run with Rscript check-diagnostics.R from this directory.
source("fit.R")
check_diagnostics <- function() {
  tmp <- tempfile()
  dir.create(tmp)
  old <- setwd(tmp)
  on.exit(setwd(old))
  set.seed(42)
  chain <- rep(1:4, each=100)
  n <- length(chain)
  fit <- list(tau=rnorm(n), network_rms=rnorm(n), discount=sample(c(.9,.95),n,TRUE),
              chi=rnorm(n), baseline_center=matrix(rnorm(3*n),n),
              baseline_global_scale=matrix(rnorm(3*n),n), alpha=matrix(rnorm(2*n),n),
              gamma=array(rnorm(4*n),c(n,2,2)))
  divvy_adaptive_diagnostics(fit,chain)
  result <- read.csv("GLSS-diagnostics.csv")
  for (j in 1:2) for (i in 1:2) {
    label <- paste0("gamma_", i+2*(j-1))
    trace <- matrix(fit$gamma[,i,j],ncol=4)
    row <- result[result$quantity==label,]
    stopifnot(nrow(row)==1L, isTRUE(all.equal(row$rhat, posterior::rhat(trace))),
              isTRUE(all.equal(row$bulk_ess, posterior::ess_bulk(trace))),
              isTRUE(all.equal(row$tail_ess, posterior::ess_tail(trace))))
  }
}
check_diagnostics()
