# Audit collapsed grid weights conditional on retained PeMS states.
# Run with Rscript check-discount.R /absolute/path/to/pems
library(bdynets)
args <- commandArgs(TRUE)
stopifnot(length(args)==1L)
panel <- readRDS(file.path(args[1],"data.rds"))
dest <- file.path(args[1],"gls","adaptive")
if (!dir.exists(dest)) dest <- file.path(args[1],"adaptive_gls")
fit <- readRDS(file.path(dest,"fit.rds"))
cfg <- fit$control
stopifnot(cfg$discount_update=="collapsed",cfg$factor_dim==1L)
tr <- fit$train_rows
Y <- fit$Y[tr,,drop=FALSE]
X <- fit$X[tr,,drop=FALSE]
Q <- fit$covariates[tr,,drop=FALSE]
R <- panel$history$recent[tr,,drop=FALSE]
pairs <- bdynets:::.gls_general_design_pairs(fit$pairs)
cid <- bdynets:::.gls_general_chain_ids(fit)
# Use evenly spaced draws and independent PG weights. This check never feeds
# back into the chain and its probabilities are conditional on visited states.
sel <- unlist(lapply(split(seq_along(cid),cid),function(ids)
  ids[round(seq(1,length(ids),length.out=min(10L,length(ids))))]),use.names=FALSE)
s <- bdynets:::.gls_general_draw_view(fit,sel,
  c("alpha","gamma","beta_path","B","L",if (!is.null(cfg$nb_size_prior)) "nb_size"))
set.seed(cfg$seed)
grid <- cfg$discount_grid
weights <- do.call(rbind,lapply(seq_along(sel),function(i) {
  size <- if (is.null(cfg$nb_size_prior)) fit$chains[[cid[sel[i]]]]$r_nb_t else s$nb_size[i]
  r <- matrix(size,nrow(Y),ncol(Y))
  p <- ncol(Q)
  H <- array(bdynets:::static_network(X,pairs,s$L[i,,1],k=ncol(Y)),c(dim(Y),1L))
  offset <- bdynets:::baseline_general(s$alpha[i,],s$gamma[i,,-p],Q[,-p]) +
    s$gamma[i,1,p]*R + bdynets:::static_network(X,pairs,s$B[i,],k=ncol(Y))
  z <- offset+H[,,1]*s$beta_path[i,,1]-log(r)
  w <- matrix(BayesLogit::rpg(length(z),h=c(Y+r),z=c(z)),nrow(Y),ncol(Y))
  w <- pmax(w,1e-10)
  response <- log(r)+(Y-r)/(2*w)-offset
  W <- vapply(grid,function(v) bdynets:::reference_path(Y,H,offset,v,cfg)$W,numeric(nrow(Y)))
  ll <- bdynets:::.gls_discount_filter(response,H,w,W)$log_likelihood+log(cfg$discount_prior)
  pr <- exp(ll-max(ll))
  data.frame(chain=cid[sel[i]],draw=sel[i],discount=grid,probability=pr/sum(pr),
             log_relative_weight=ll-max(ll))
}))
print(aggregate(probability~discount,weights,mean))
write.csv(weights,file.path(dest,"discount_weights.csv"),row.names=FALSE)
