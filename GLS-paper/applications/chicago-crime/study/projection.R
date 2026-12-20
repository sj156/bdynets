# Freeze the network decision on 2014. Keep the continuous parent's states
# and parameter draws, updating the filter separately for each candidate.
chicago_dss <- function(fit,settings,folder) {
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  cfg <- fit$control
  cfg$dss_max_draws <- settings$path_draws
  cfg$dss_validation_draws <- settings$validation_draws
  cfg$dss_n_lambda <- settings$penalties
  P <- fit$pairs
  own <- P$target==P$source
  stopifnot(sum(own)==1104L,sum(!own)==5312L,cfg$dss_weight=="intensity",
            ncol(fit$covariates)==3L,identical(fit$train_rows,1:36))
  X <- fit$X
  Q <- fit$covariates
  valid <- 37:48
  tr <- fit$train_rows
  # Use the package path generator and loss. Saving matched monthly losses
  # lets an interrupted validation resume without touching either MCMC fit.
  path <- bdynets:::run_general_dss(fit,X[tr,],Q[tr,],X,Q,fit$Y,valid,fit$signal,
                                   cfg,path_only=TRUE,keep_own=TRUE)
  D <- path$multipliers
  stopifnot(all(is.finite(D)),all(D>=0),all(D[own,]==1),all(D[,ncol(D)]==1),
            all(D[!own,1]==0))
  cid <- bdynets:::.gls_general_chain_ids(fit)
  subset_draws <- function(n,key) {
    ids <- bdynets:::.gls_general_draw_indices(cid,n,bdynets:::method_seed(key,fit$signal,cfg))
    stopifnot(length(ids)==n,all(table(cid[ids])==n/cfg$n_chains))
    ids
  }
  draws <- subset_draws(cfg$dss_max_draws,"general DSS")
  ids <- subset_draws(cfg$dss_validation_draws,"general DSS validation draws")
  seed <- bdynets:::method_seed("general DSS validation CRN",fit$signal,cfg)
  v <- bdynets:::.gls_general_draw_view(fit,ids,bdynets:::.gls_general_prediction_fields)
  loss <- vapply(seq_len(ncol(D)),function(i) {
    cache <- file.path(folder,sprintf("candidate-%03d.rds",i))
    key <- object_hash(list(ids,seed,D[,i],valid))
    if (!file.exists(cache)) {
      message("DSS validation ",i,"/",ncol(D),", neighbor terms ",path$path$n_selected[i]-sum(own))
      err <- bdynets:::validation_general_loss(v,X,Q,fit$Y,valid,D[,i],seq_along(ids),
                                              seed,cfg,"mean_neg_log_prob")
      store_rds(list(key=key,loss=err,checksum=object_hash(err)),cache)
    }
    rec <- readRDS(cache)
    stopifnot(identical(rec$key,key),identical(rec$checksum,object_hash(rec$loss)),
              length(rec$loss)==12L,all(is.finite(rec$loss)))
    rec$loss
  },numeric(12L))
  rm(v)
  sizes <- path$path$n_selected
  choice <- bdynets::gls_dss_one_se(loss,sizes,settings$block_months)
  pick <- choice$pick
  selected <- D>cfg$dss_zero_tolerance
  n_pairs <- apply(selected,2,function(active)
    nrow(unique(P[active & !own,c("source","target")])))
  tab <- data.frame(candidate=seq_len(ncol(D)),type=path$path$candidate_type,
                    penalty=path$path$lambda,n_selected=sizes,n_selected_neighbors=sizes-sum(own),
                    n_pairs=n_pairs,validation_loss=choice$loss,paired_se=choice$paired_se,
                    eligible=choice$eligible,minimum=seq_along(sizes)==choice$best,
                    one_se=seq_along(sizes)==pick)
  for (b in 1:2) tab[[paste0("choice_block_",b)]] <- seq_along(sizes)==
    bdynets::gls_dss_one_se(loss,sizes,b)$pick
  terms <- data.frame(P[,c("target","source","lag")],own=own,
                      active_input=colSums(abs(X[tr,P$predictor]))>0,
                      weight=D[,pick],retained=selected[,pick])
  stopifnot(sum(terms$retained)==tab$n_selected[pick],all(terms$weight[own]==1))
  # This record is committed before any 2015 forecast from the projection.
  list(path=tab,terms=terms,d=as.numeric(D[,pick]),multipliers=D,loss=loss,
       validation_rows=valid,criterion="mean_neg_log_prob",block=choice$block,
       path_ids=draws,validation_ids=ids,seed=seed)
}

chicago_project <- function(fit,parent,decision) {
  d <- decision$d
  # Retain exactly the parent's forecast draw IDs and random number streams.
  # Only apply the multipliers in the linear predictor and sequential filter.
  z <- parent
  z$model <- "glss"
  z$parent <- "gls"
  z$diag <- NULL
  z$elapsed <- NULL
  if (all(d==1)) return(z)
  fc <- bdynets:::predict_general_gls(fit,fit$X,fit$covariates,fit$Y,37:60,integer(),
                                      d,"formal",fit$signal,fit$control)
  a <- fc$lambda
  y <- fc$y
  chain <- chicago_draws(fit)$chain
  stopifnot(all(dim(a)==c(24,552,length(chain))),all(is.finite(a)),all(a>0))
  z$m[] <- apply(a,1:2,mean)
  z$lp[] <- apply(dpois(c(z$obs),a,log=TRUE),1:2,function(x) {
    peak <- max(x)
    peak+log(mean(exp(x-peak)))
  })
  z$lo[] <- apply(y,1:2,quantile,.025,type=1)
  z$hi[] <- apply(y,1:2,quantile,.975,type=1)
  z$tq[] <- apply(apply(y,c(1,3),sum),1,quantile,c(.025,.975),type=1)
  for (i in seq_along(z$means)) z$means[[i]][] <- apply(a[,,chain==i,drop=FALSE],1:2,mean)
  z$clips[] <- do.call(rbind,lapply(list(1:12,13:24),function(i)
    c(sum(a[i,,]==exp(-15)),sum(a[i,,]==exp(12)))))
  z
}
