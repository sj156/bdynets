# Audit one draw field at a time to limit memory use on the full panel.
# Run with Rscript check-edges.R /absolute/path/to/pems
library(bdynets)
args <- commandArgs(TRUE)
stopifnot(length(args)==1L)
dest <- file.path(args[1],"adaptive-gls","fit")
if (!dir.exists(dest)) dest <- file.path(args[1],"adaptive_gls")
fit <- readRDS(file.path(dest,"fit.rds"))
n <- fit$control$n_chains
stopifnot(n>=2L,fit$control$factor_dim==1L)
ids <- bdynets:::.gls_general_chain_ids(fit)
stopifnot(identical(as.integer(ids),rep(seq_len(n),each=length(ids)/n)))
labels <- colnames(fit$Y)
index <- with(fit$pairs,data.frame(edge=pair_id,source=labels[source],
                                   target=labels[target],lag=lag))
audit <- function(field) {
  draws <- gls_read_general_draws(fit,field)[[field]]
  dim(draws) <- c(length(ids),nrow(index))
  stats <- t(vapply(seq_len(nrow(index)),function(i) {
    x <- matrix(draws[,i],ncol=n)
    c(mean=mean(x),rhat=posterior::rhat(x),bulk=posterior::ess_bulk(x),
      tail=posterior::ess_tail(x))
  },numeric(4)))
  data.frame(parameter=field,index,stats)
}
results <- do.call(rbind,lapply(c("theta_average","amplitude","B","L"),audit))
write.csv(results,file.path(dest,"edge_diagnostics.csv"),row.names=FALSE)
flag <- !is.finite(results$rhat) | results$rhat>1.01 |
        !is.finite(results$bulk) | results$bulk<400
print(table(results$parameter,flag))
print(head(results[order(-results$rhat,na.last=FALSE),],10),row.names=FALSE)
