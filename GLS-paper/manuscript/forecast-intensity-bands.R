# Replay posterior forecasts from completed checkpoints; no sampling or checkpoint writes.
# Run from applications/divvy: Rscript forecast-intensity-bands.R 3h|24h [results-root] [draws; default 4500]
args <- commandArgs(TRUE)
horizon <- match.arg(args[1], c("3h","24h"))
if(!length(args) %in% 2:3) stop("Supply 3h or 24h and the result parent")
results <- normalizePath(args[2],mustWork=TRUE)
n_draws <- if (length(args) >= 3) as.integer(args[3]) else 4500L
stopifnot(!is.na(n_draws), n_draws >= 10, n_draws <= 250000, n_draws %% 10 == 0)
arm <- if (horizon == "3h") "divvy-summer" else "divvy-summer-24h"
run <- file.path(results, arm, "gls")
# The production library includes the lagged-design forecast implementation used by this fit.
lib <- file.path(results,arm,"glss-R-library")
stopifnot(dir.exists(file.path(lib,"bdynets")))
.libPaths(c(lib,.libPaths()))
library(bdynets)
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root <- normalizePath(file.path(dirname(normalizePath(script)),"../applications/divvy/workstation"))
source(file.path(root,"design.R"))
lags <- divvy_lags
starts <- divvy_refits
if (horizon == "3h") {
  zip <- file.path(root,"divvy-summer-common-inputs.zip")
  readm <- function(n,...) read.csv(unz(zip,n),...)
  tab <- do.call(rbind,lapply(c("training","validation","evaluation"),function(n)readm(paste0(n,".csv"))))
  id <- readm("edges.csv")$Edge
  ts <- unique(tab$timestamp)
  stopifnot(identical(tab$edge,rep(id,length(ts))),identical(tab$timestamp,rep(ts,each=24)))
  A <- as.matrix(readm("A.csv",header=FALSE));dimnames(A) <- list(id,id)
  mat <- function(x) matrix(x,ncol=24,byrow=TRUE,dimnames=list(NULL,id))
  Y <- mat(tab$observed)
  tr <- which(ts<starts[1]);va <- which(ts>="2026-07-16" & ts<"2026-08");te <- which(ts>=starts[1] & ts<"2026-09")
  X <- do.call(cbind,lapply(lags,function(k) {
    divvy_log_history(mat(tab[[paste0("lag_",k)]]), tr)
  }))
} else {
  source(file.path(root,"24h/data.R"))
  id <- ids
tr <- train_for(blocks[[1]])
te <- unlist(blocks)
X <- do.call(cbind,lapply(lags,function(k) divvy_log_history(Yall[origin-(k-1L),],tr)))
}
Q <- model.matrix(~factor(substr(ts,12,13))+factor(format(as.Date(ts),"%u")))[,-1]
dimnames(A) <- list(id,id)
graph <- gls_graph(data.frame(name=id),A)
iters <- 50000L
ctrl <- gls_control("quick",n_iter=iters,burn_mcmc=iters%/%2L,n_chains=10L,thin=1L,
  parallel_chains=TRUE,seed=20260904L,fixed_tau=NULL,affinity_model="graph_laplace",
  discount_update="collapsed",predictive_draws=n_draws)
pairs <- gls_all_pairs(graph,ctrl,lags=lags)
pairs <- subset(pairs,source==target | A[cbind(target,source)]>0)
pairs$predictor <- as.integer(pairs$source+(match(pairs$lag,lags)-1L)*ncol(Y))

cp <- file.path(run, "checkpoint")
store <- readRDS(file.path(cp, "run.rds"))$store
store$path <- file.path(cp, basename(store$path))
files <- Sys.glob(file.path(cp, "chain-*", "state-0000050000.rds"))
chains <- lapply(files, function(file) readRDS(file)$result[c("chain_id","draw_chunks")])
stopifnot(identical(vapply(chains, "[[", integer(1), "chain_id"), 1:10))
fit <- structure(list(chains=chains, draw_store=store, X=X, Y=Y, pairs=pairs,
  covariates=Q, train_rows=tr, signal=0, control=ctrl, label="summer"),class="gls_general_fit")
if (horizon == "3h") {
  prediction <- predict(fit,rows=te,d=rep(1,nrow(pairs)))
  rates <- prediction$lambda
  counts <- prediction$y
  rm(prediction)
} else {
  indices <- bdynets:::.gls_general_draw_indices(bdynets:::.gls_general_chain_ids(fit),ctrl$predictive_draws,917L)
  v <- bdynets:::.gls_general_draw_view(fit,indices,bdynets:::.gls_general_prediction_fields)
  rates <- array(NA_real_,c(length(te),24,length(indices)))
  set.seed(917)
  for (s in seq_along(indices)) {
    beta <- v$final_beta[s,]
    ref <- bdynets:::stored_reference(v,s)
    discount <- bdynets:::stored_discount(v,s)
    evolution <- bdynets:::stored_evolution(v)
    loading <- matrix(v$L[s,,],nrow(pairs),length(beta))
    design <- bdynets:::.gls_general_prediction_design(X,Q,pairs,v$alpha[s,],v$gamma[s,,],
                                                         v$B[s,],loading,rep(1,nrow(pairs)))
    last <- max(tr)
    for (i in seq_along(te)) {
      t <- te[i]
      cutoff <- findInterval(origin[t],target)
      stopifnot(last<=cutoff,cutoff<t)
      while(last<cutoff) {
        last <- last+1L
        h <- matrix(design$H[last,,],24,length(beta))
        step <- bdynets:::forecast_factor_step(beta,ref,discount,evolution,h,design$base[last,],
               Y[last,],bdynets:::r_nb_from_previous(Y[last-1L,],ctrl),ctrl$reference_backend)
        beta <- step$beta
        ref <- step$ref
      }
      # Marginalize Gaussian random-walk innovations across unobserved workday slots.
      steps <- t-cutoff
      variance <- if(evolution=="unit") steps else ref$C*expm1(-steps*log(discount))
      future <- beta+rnorm(length(beta),sd=sqrt(variance))
      eta <- design$base[t,]+matrix(design$H[t,,],24,length(beta)) %*% future
      rates[i,,s] <- exp(pmax(-15,pmin(12,eta)))
    }
  }
  counts <- array(rpois(length(rates),rates),dim(rates))
}
archived <- read.csv(file.path(run, "august-forecasts.csv"))
stopifnot(identical(archived$timestamp, as.character(ts[te])),
          identical(names(archived)[-1], id), dim(rates)[3] == n_draws)
mu <- apply(rates, 1:2, mean)
if (n_draws == 450L) stopifnot(max(abs(mu - as.matrix(archived[id]))) < 1e-7)
limits <- apply(rates, 1:2, quantile, probs=c(.025,.975), names=FALSE)
pred <- apply(counts, 1:2, quantile, probs=c(.025,.975), type=1, names=FALSE)
saveRDS(list(timestamp=archived$timestamp, ids=id, draws=n_draws, mean=mu,
             lower=limits[1,,], upper=limits[2,,],
             pred_lower=pred[1,,], pred_upper=pred[2,,]),
        sprintf("divvy-forecast-%s-%d.rds", horizon,n_draws), version=2)

# Score both the marginal forecasts and the sum of all routes within each
# joint draw. Average Poisson probabilities stably on the log scale.
obs <- Y[te,,drop=FALSE]
log_score <- function(observed, lambda) {
  z <- dpois(observed, lambda, log=TRUE)
  peak <- max(z)
  -(peak + log(mean(exp(z - peak))))
}
route_nlp <- vapply(seq_along(obs), function(i) {
  t <- (i-1L) %% nrow(obs) + 1L
  j <- (i-1L) %/% nrow(obs) + 1L
  log_score(obs[t,j], rates[t,j,])
}, numeric(1))
total_rates <- apply(rates,c(1,3),sum)
total_counts <- apply(counts,c(1,3),sum)
total_obs <- rowSums(obs)
total_nlp <- vapply(seq_along(total_obs), function(i)
  log_score(total_obs[i], total_rates[i,]), numeric(1))
total_limits <- apply(total_counts,1,quantile,probs=c(.025,.975),type=1,names=FALSE)
score <- function(y, point, nlp, lo, hi) {
  error <- point-y
  c(mae=mean(abs(error)),rmse=sqrt(mean(error^2)),nlp=mean(nlp),
    coverage=100*mean(y>=lo & y<=hi),width=mean(hi-lo))
}
scores <- rbind(route=score(obs,mu,route_nlp,pred[1,,],pred[2,,]),
                total=score(total_obs,rowSums(mu),total_nlp,total_limits[1,],total_limits[2,]))
error <- mu-obs
saveRDS(list(scores=scores, cross_share=1-sum(error^2)/sum(rowSums(error)^2),
             at_bounds=sum(rates<=exp(-15) | rates>=exp(12)), n_rates=length(rates),
             daily_mae=tapply(rowMeans(abs(error)),as.Date(ts[te]),mean)),
        sprintf("divvy-scores-%s-%d.rds",horizon,n_draws),version=2)
