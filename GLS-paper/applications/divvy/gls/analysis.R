divvy_diagnostics <- function(fit,s) {
  # A sign flip of both L and beta leaves all these quantities unchanged.
  fields <- c("tau","network_rms","discount","theta_average",if (!is.null(fit$control$nb_size_prior)) "nb_size")
  if(!is.null(s$aff)) fields <- c(fields,"chi")
  ids <- bdynets:::.gls_general_chain_ids(fit)
  pieces <- vector("list",length(fit$chains))
  for(i in seq_along(fit$chains)) {
    ch <- fit$chains[[i]]
    z <- bdynets:::.gls_read_disk_draws(list(ch),fit$draw_store$path,fit$control,
                                        seq_len(ch$draw_chunks$n_saved),fields)
    a <- z$theta_average
    m <- data.frame(average_coefficient_rms=sqrt(rowMeans(a^2)))
    for(v in intersect(c("tau","network_rms","discount","chi","nb_size"),fields)) m[[v]] <- z[[v]]
    if(nrow(s$pairs)>=630L) {
      for(k in c(2,7,12,17)) {
        w <- with(s$pairs,which(target==1L & source==k & lag==min(lag)))
        if(length(w)==1L) m[[sprintf("e%02d_average",k)]] <- a[,w]
      }
    }
    pieces[[i]] <- m
  }
  vals <- do.call(rbind,pieces)
  stopifnot(all(is.finite(as.matrix(vals))),nrow(vals)==length(ids))
  stats <- do.call(rbind,lapply(names(vals),function(nm) {
    x <- matrix(vals[[nm]],ncol=length(pieces))
    data.frame(quantity=nm,mean=mean(x),sd=sd(as.vector(x)),rhat=posterior::rhat(x),
               ess_bulk=posterior::ess_bulk(x),ess_tail=posterior::ess_tail(x))
  }))
  half <- do.call(rbind,lapply(seq_along(pieces),function(i) {
    x <- pieces[[i]]
    bind <- function(ii,label) data.frame(chain=i,segment=label,as.list(colMeans(x[ii,,drop=FALSE])))
    h <- seq_len(nrow(x)%/%2L)
    rbind(bind(h,"first"),bind(-h,"last"),bind(seq_len(nrow(x)),"all"))
  }))
  ans <- list(diagnostics=stats,chain_segments=half)
  if(!s$static) ans$discount_occupancy <- do.call(rbind,lapply(seq_along(pieces),function(i){
    z <- pieces[[i]]$discount
    data.frame(chain=i,discount=fit$control$discount_grid,
      frequency=vapply(fit$control$discount_grid,function(x)mean(z==x),0.0),
      changes=sum(diff(z)!=0))
  }))
  ans
}

# Direct forecasts use the state conditional on the last weekday response available
# at issuance. Advance the filter with known counts only. No hypothetical updates.
day_ahead_rates <- function(fit,d,ids) {
  v <- bdynets:::.gls_general_draw_view(fit,ids,bdynets:::.gls_general_prediction_fields)
  ctrl <- fit$control
  stopifnot(ctrl$factor_dim==1L,ctrl$factor_evolution=="discount")
  out <- array(NA_real_,c(length(d$test),24L,length(ids)))
  set.seed(ctrl$seed+917L)
  for (j in seq_along(ids)) {
    beta <- v$final_beta[j,]
    ref <- bdynets:::stored_reference(v,j)
    dis <- v$discount[j]
    design <- bdynets:::.gls_general_prediction_design(d$X,d$Q,fit$pairs,v$alpha[j,],
         v$gamma[j,,],v$B[j,],matrix(v$L[j,,],ncol=1L))
    last <- max(d$train)
    for(i in seq_along(d$test)) {
      t <- d$test[i]
      cutoff <- d$cut[i]
      stopifnot(last<=cutoff,cutoff<t)
      while(last<cutoff) {
        last <- last+1L
        step <- bdynets:::forecast_factor_step(beta,ref,dis,"discount",
          matrix(design$H[last,,],24L,1L),design$base[last,],d$Y[last,],
          if (is.null(v$nb_size)) bdynets:::r_nb_from_previous(d$Y[last-1L,],ctrl) else v$nb_size[j],ctrl$reference_backend)
        beta <- step$beta
        ref <- step$ref
      }
      pred <- beta+rnorm(1L,sd=sqrt(ref$C*expm1(-(t-cutoff)*log(dis))))
      eta <- design$base[t,]+design$H[t,,]*pred
      out[i,,j] <- exp(pmax(-15,pmin(12,eta)))
    }
  }
  list(lambda=out,nb_size=v$nb_size)
}

divvy_loss <- function(x) {
  err <- x$mean-x$observed
  data.frame(n=nrow(x),mae=mean(abs(err)),rmse=sqrt(mean(err^2)),nlpd=mean(x$nlpd),
        coverage95=100*mean(x$observed>=x$lower & x$observed<=x$upper),
        width=mean(x$upper-x$lower))
}
divvy_predict <- function(fit,s,job) {
  d <- s$d
  te <- d$test
  cfg <- fit$control
  chain <- bdynets:::.gls_general_chain_ids(fit)
  seed <- bdynets:::method_seed("general prediction",paste("divvy",0),cfg)
  ids <- bdynets:::.gls_general_draw_indices(chain,cfg$predictive_draws,seed)
  stopifnot(!is.unsorted(ids,strictly=TRUE),length(ids)==cfg$predictive_draws,
            all(table(chain[ids])==length(ids)/cfg$n_chains))
  if(job$horizon==3L) {
    stopifnot(all(d$cut==te-1L),te[1L]==max(d$train)+1L)
    fc <- bdynets:::predict_general_gls(fit,d$X,d$Q,d$Y,te,
                      label="divvy",signal=0,cfg=cfg)
  } else {
    fc <- day_ahead_rates(fit,d,ids)
  }
  a <- fc$lambda
  sizes <- fc$nb_size
  if (!is.null(cfg$nb_size_prior)) stopifnot(length(sizes)==length(ids))
  stopifnot(all(is.finite(a)),all(a>0),identical(dim(a),c(length(te),24L,length(ids))))
  n <- length(te)*24L
  dim(a) <- c(n,length(ids))
  set.seed(cfg$seed+177L)
  if (is.null(sizes)) yrep <- matrix(rpois(length(a),a),n)
  point <- data.frame(time=rep(d$times[te],24L),origin=rep(d$origin,24L),
             last_known=rep(d$last_known,24L),route=rep(colnames(d$Y),each=length(te)),
             observed=as.vector(d$Y[te,]))
  if (is.null(sizes)) logmass <- matrix(dpois(point$observed,as.vector(a),log=TRUE),n)
  bound <- a<=exp(-15) | a>=exp(12)
  calc <- function(jj) {
    if (!is.null(sizes)) {
      pred <- bdynets::gls_count_mixture_forecast(fc$lambda[,,jj,drop=FALSE],
        d$Y[te,,drop=FALSE],nb_size=sizes[jj])
      return(data.frame(mean=c(pred$mean),lower=c(pred$lower),upper=c(pred$upper),nlpd=-c(pred$logprob)))
    }
    z <- logmass[,jj,drop=FALSE]
    top <- apply(z,1,max)
    qs <- t(apply(yrep[,jj,drop=FALSE],1L,quantile,probs=c(.025,.975),type=1,names=FALSE))
    data.frame(mean=rowMeans(a[,jj,drop=FALSE]),lower=qs[,1],upper=qs[,2],
      nlpd=-(top+log(rowMeans(exp(z-top)))))
  }
  x <- cbind(point,calc(seq_along(ids)))
  stopifnot(all(is.finite(x$nlpd)),all(x$lower<=x$upper))
  per <- lapply(split(seq_along(ids),chain[ids]),calc)
  m <- do.call(cbind,lapply(per,function(z) z$mean))
  scores <- function(z,i) rbind(
    cbind(chain=i,scope="all",divvy_loss(z)),
    cbind(chain=i,scope="e01",divvy_loss(z[z$route=="e01",])))
  by_chain <- do.call(rbind,lapply(seq_along(per),function(i) scores(cbind(point,per[[i]]),i)))
  for(i in seq_along(per)) x[[paste0("mean_chain",i)]] <- m[,i]
  delta <- apply(m,1,function(v)diff(range(v)))
  list(forecasts=x,scores=scores(x,0L),chain_scores=by_chain,
       prediction_check=data.frame(draws=ncol(a),rate_bounds=sum(bound),rate_values=length(a),
              mean_chain_range=mean(delta),p95_chain_range=unname(quantile(delta,.95))))
}
