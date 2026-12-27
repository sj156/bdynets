# Score a posterior mixture only at measured targets. The per-slot terms
# average to one pooled loss per valid detector-time cell, even on partial days.
pems_masked_loss <- function(y,lambda,mask,nb_size=NULL) {
  stopifnot(is.logical(mask),identical(dim(y),dim(mask)),sum(mask)>0L,
            identical(dim(lambda)[1:2],dim(y)),all(is.finite(y[mask])))
  log_sum <- matrix(-Inf,nrow(y),ncol(y))
  for (i in seq_len(dim(lambda)[3])) {
    term <- if (is.null(nb_size)) dpois(y[mask],lambda[,,i][mask],log=TRUE) else
      dnbinom(y[mask],size=nb_size[i],mu=lambda[,,i][mask],log=TRUE)
    prev <- log_sum[mask]
    log_sum[mask] <- pmax(prev,term) + log1p(exp(-abs(prev-term)))
  }
  loss <- matrix(0,nrow(y),ncol(y))
  loss[mask] <- log(dim(lambda)[3])-log_sum[mask]
  stopifnot(all(is.finite(loss)))
  rowSums(loss)*nrow(y)/sum(mask)
}

pems_settings <- function(panel) {
  profile <- panel$identity$profile
  val <- switch(profile,smoke=c(3,12,12,4),pilot=c(3,300,120,24),
                "pilot-long"=c(8,400,240,50),full=c(10,1000,400,100))
  cfg <- panel$config
  data.frame(profile=profile,sites=length(cfg$sites),chains=val[1],iterations=cfg$iterations,
             warmup=cfg$burn,draws=cfg$draws,seed=panel$seed,path_draws=val[2],
             validation_draws=val[3],penalties=val[4],block=96L)
}

pems_dss <- function(fit,x,settings,folder) {
  tr <- x$split$train
  va <- x$split$validation
  cfg <- fit$control
  cfg$dss_max_draws <- as.integer(settings$path_draws)
  cfg$dss_validation_draws <- as.integer(settings$validation_draws)
  cfg$dss_n_lambda <- as.integer(settings$penalties)
  P <- fit$pairs
  own <- P$source==P$target
  X <- fit$X
  Q <- fit$covariates
  stopifnot(identical(tr,fit$train_rows),identical(va,769:1056),all(fit$Y==x$Y),
            identical(fit$lags,c(1L,480L)),ncol(Q)==8L,cfg$dss_weight %in% c("fisher","intensity"),
            sum(own)==2L*ncol(x$Y),all(P$predictor==P$source+(P$lag==480)*ncol(x$Y)))
  path <- bdynets:::run_general_dss(fit,X[tr,],Q[tr,],X,Q,fit$Y,va,fit$signal,cfg,
                                    path_only=TRUE,keep_own=TRUE)
  D <- path$multipliers
  stopifnot(all(is.finite(D)),all(D>=0),all(D[own,]==1),all(D[,ncol(D)]==1),
            all(D[!own,1]==0))
  cid <- bdynets:::.gls_general_chain_ids(fit)
  draw_ids <- function(n,key) {
    ids <- bdynets:::.gls_general_draw_indices(cid,n,bdynets:::method_seed(key,fit$signal,cfg))
    stopifnot(length(ids)==n,length(unique(cid[ids]))==settings$chains,
              all(table(cid[ids])==n/settings$chains))
    ids
  }
  path_ids <- draw_ids(cfg$dss_max_draws,"general DSS")
  ids <- draw_ids(cfg$dss_validation_draws,"general DSS validation draws")
  seed <- bdynets:::method_seed("general DSS validation CRN",fit$signal,cfg)
  view <- bdynets:::.gls_general_draw_view(fit,ids,bdynets:::.gls_general_prediction_fields)
  valid <- x$quality_mask[va,,drop=FALSE]
  truth <- x$Y_raw[va,,drop=FALSE]
  # Preserve the package filter, draw order and RNG. Only the final scoring
  # function sees the mask. Imputed working counts still update the state.
  eval_path <- bdynets:::validation_general_loss
  env <- new.env(parent=environment(eval_path))
  env$gls_dss_validation_loss <- function(observed,lambda,criterion,nb_size=NULL) {
    stopifnot(criterion=="mean_neg_log_prob",all(observed[valid]==truth[valid]))
    pems_masked_loss(truth,lambda,valid,nb_size)
  }
  stopifnot("gls_dss_validation_loss" %in% all.names(body(eval_path)))
  environment(eval_path) <- env
  loss <- vapply(seq_len(ncol(D)),function(i) {
    file <- file.path(folder,sprintf("loss-%03d.rds",i))
    key <- digest::digest(list(D[,i],ids,seed,valid),algo="sha256")
    if (!file.exists(file)) {
      message("Validating GLSS candidate ",i,"/",ncol(D))
      l <- eval_path(view,X,Q,fit$Y,va,D[,i],seq_along(ids),seed,cfg,"mean_neg_log_prob")
      record <- list(key=key,loss=l,checksum=digest::digest(l,algo="sha256"))
      bdynets::bdynets_atomic_write(file,function(tmp) saveRDS(record,tmp))
    }
    r <- readRDS(file)
    stopifnot(identical(r$key,key),identical(r$checksum,digest::digest(r$loss,algo="sha256")))
    r$loss
  },numeric(length(va)))
  size <- path$path$n_selected
  choice <- bdynets::gls_dss_one_se(loss,size,settings$block)
  keep <- D>cfg$dss_zero_tolerance
  candidates <- seq_len(ncol(D))
  tab <- data.frame(candidate=candidates,type=path$path$candidate_type,
    penalty=path$path$lambda,n_selected=size,n_selected_neighbors=size-sum(own),
    n_pairs=apply(keep,2,function(v) nrow(unique(P[v & !own,c("target","source")]))),
    validation_loss=choice$loss,paired_se=choice$paired_se,eligible=choice$eligible,
    minimum=candidates==choice$best,one_se=candidates==choice$pick)
  # The three dates are the units for the omission diagnostic.
  for (j in 1:3) {
    ix <- (seq_along(va)-1L)%/%96L != j-1L
    tab[[paste0("omit_day_",j)]] <- candidates==bdynets::gls_dss_one_se(loss[ix,],size,96L)$pick
  }
  d <- D[,choice$pick]
  terms <- data.frame(target=x$series_labels[P$target],source=x$series_labels[P$source],
                      lag=P$lag,own=own,multiplier=d,retained=keep[,choice$pick])
  list(path=tab,terms=terms,d=d,validation=va,valid=sum(valid),loss=loss,multipliers=D,
       validation_ids=ids,path_ids=path_ids,seed=seed)
}

pems_project <- function(fit,x,d,parent) {
  if (all(d==1)) {
    parent$model <- "glss"
    return(parent)
  }
  post <- c(x$split$validation,x$split$test)
  fc <- bdynets:::predict_general_gls(fit,fit$X,fit$covariates,fit$Y,post,integer(),d,
                                      "formal",fit$signal,fit$control)
  fc$rows <- post
  fc$label <- "glss"
  z <- bdynets::gls_forecast_summary(fc,fit$Y,level=.95,quantile_type=1L)
  idx <- cbind(z$row,z$series)
  z$observed <- x$Y_raw[idx]
  z$valid <- x$quality_mask[idx]
  z$timestamp <- x$time_labels[z$row]
  z$period <- ifelse(z$row %in% x$split$test,"test","validation")
  stopifnot(all(is.finite(z$log_score[z$valid])),all(is.finite(z$mean_intensity)))
  z
}
