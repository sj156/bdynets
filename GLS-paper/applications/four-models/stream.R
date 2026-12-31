# The full fit stays on disk. Each prediction call uses the original
# chain-major draw IDs, so changing chunk boundaries leaves the simulation
# streams and the synchronization across sites unchanged.
.forecast_sha <- function(file) digest::digest(file=file,algo="sha256")
.forecast_names <- function(i) sprintf("forecast/chunk-%05d.rds",i)

# Write the receipt last. An interrupted write without a receipt is reused
# only after the recomputed file matches byte for byte.
.forecast_write <- function(x,path) {
  tmp <- tempfile(".writing-",dirname(path))
  on.exit(unlink(tmp))
  saveRDS(x,tmp,compress="gzip")
  hash <- .forecast_sha(tmp)
  if(file.exists(path)) {
    if(!identical(hash,.forecast_sha(path)))stop("Conflicting forecast file ",path)
  } else if(!file.rename(tmp,path))stop("Unable to publish ",path)
  hash
}

# Hash the identities of the input draws, excluding worker PIDs, elapsed
# times and other session information that may change when resuming.
.forecast_block <- function(f,rows,ids,seed,cores,path,key,expected=NULL) {
  receipt <- paste0(path,".receipt")
  if(file.exists(receipt)){
    r <- readRDS(receipt)
    if(!identical(r$key,key) || !identical(r$draws,ids) ||
       !file.exists(path) || !identical(.forecast_sha(path),r$sha256))
      stop("Mismatched or damaged forecast checkpoint ",path)
    p <- readRDS(path)
    hash <- r$sha256
  } else {
    p <- stats::predict(f,rows=rows,draws=ids,seed=seed,
                        max_workers=cores,rate_moments=TRUE)
  }
  shape <- c(length(rows),ncol(f$Y),length(ids))
  ch <- length(f$chains)
  per <- length(ids)%/%ch
  stopifnot(identical(p$draws,ids),identical(p$label,f$control$matched),
            identical(p$rows,as.integer(rows)),identical(dim(p$mean),shape[1:2]),
            identical(dim(p$lambda),shape),identical(dim(p$y),shape),
            all(is.finite(p$lambda)),all(p$lambda>=0),all(is.finite(p$y)),all(p$y>=0),
            all(is.finite(p$mean)),all(p$mean>0))
  if(f$control$likelihood=="nb") {
    # Compare both resumed and freshly simulated sizes to the exact
    # checkpoint values extracted during diagnostics.
    stopifnot(length(expected)==length(ids),all(expected>0),identical(c(p$nb_size),expected))
  } else stopifnot(is.null(p$nb_size))
  u <- p$rate_moments
  if(!file.exists(receipt)){
    stopifnot(identical(dim(u$location),shape),identical(dim(u$variance),shape),
              all(is.finite(u$variance)),all(u$variance>=0),all(is.finite(u$location)))
    conditional <- matrix(exp(u$location+u$variance/2),length(p$mean))
    peak <- matrix(matrixStats::rowMaxs(conditional),nrow(p$mean),dimnames=dimnames(p$mean))
    stopifnot(max(abs(rowMeans(conditional)/c(p$mean)-1))<1e-8,
              max(abs(peak/length(ids)/p$mean-u$max_share))<1e-8)
    for(j in seq_len(ch)){
      q <- rowMeans(conditional[,(j-1L)*per+seq_len(per),drop=FALSE])
      stopifnot(max(abs(q-c(u$chain_mean[,,j]))/pmax(1,abs(q)))<1e-8)
    }
    # Keep every synchronized count, rate and NB size. Store summaries of
    # intermediate Gaussian moments only, after verifying the integrated mean.
    p$rate_moments <- list(chain_mean=u$chain_mean,peak=peak,max_variance=max(u$variance))
    if(max(p$y)<=.Machine$integer.max && all(p$y==floor(p$y)))storage.mode(p$y) <- "integer"
    hash <- .forecast_write(p,path)
    .forecast_write(list(key=key,draws=ids,sha256=hash),receipt)
  }
  u <- p$rate_moments
  stopifnot(identical(dim(u$chain_mean),c(shape[1:2],ch)),
            identical(dim(u$peak),shape[1:2]),all(is.finite(u$peak)),
            is.finite(u$max_variance),u$max_variance>=0)
  # Return only summaries. No forecast ensemble survives this call.
  list(mean=p$mean,chain_mean=u$chain_mean,peak=u$peak,
       max_variance=u$max_variance,sha256=hash)
}

predict_study <- function(f,d,ids,seed,cores,folder,block_limit=20L,version=NULL) {
  if(is.null(version) && exists("root") && file.exists(file.path(root,"stream.R")))
    version <- unname(tools::md5sum(file.path(root,"stream.R")))
  cf <- f$control
  n <- (cf$n_iter-cf$burn_mcmc)%/%cf$thin
  ch <- length(f$chains)
  stopifnot(length(block_limit)==1L,block_limit%in%1:20,!is.null(f$draw_store),cf$n_chains==ch,length(ids)>0L,
            length(ids)%%ch==0L,!is.unsorted(ids,strictly=TRUE),
            all(is.finite(ids)),all(ids==floor(ids)),all(ids>=1L&ids<=n*ch),
            all(tabulate((ids-1L)%/%n+1L,ch)==length(ids)%/%ch))
  sizes <- lapply(f$chains,function(x)x$draw_chunks$sizes)
  if(!all(vapply(sizes,function(z)length(z)>0L && sum(z)==n && all(z>0 & z<=100),TRUE)))
    stop("Streaming forecasts require complete disk checkpoints of at most 100 draws per chain.")
  ids <- as.integer(ids)
  bychain <- matrix(ids,ncol=ch)
  stopifnot(all(sweep(bychain,2,(seq_len(ch)-1L)*n,"-")==bychain[,1L]))
  # At full settings one call takes 20 positions per chain out of 200
  # consecutive saved draws. predict() opens one 100-draw chunk at a time.
  # The second limit also bounds tiny tests with denser selection.
  nb <- if(cf$likelihood=="nb")matrix(.study_nb_lookup(f,folder,ids),ncol=ch)
  group <- (bychain[,1L]-1L)%/%200L
  blocks <- split(seq_len(nrow(bychain)),cumsum(c(TRUE,diff(group)!=0L |
                         seq_len(nrow(bychain)-1L)%%block_limit==0L)))
  chunk_draws <- unname(lapply(blocks,function(ii)as.integer(bychain[ii,,drop=FALSE])))
  paths <- .forecast_names(seq_along(blocks))
  dir.create(file.path(folder,"forecast"),showWarnings=FALSE,recursive=TRUE)
  key <- digest::digest(list(version,f$control,lapply(f$chains,"[[","draw_chunks"),
      f$graph$K,f$train_rows,f$Y,f$lags$X,f$layout,f$covariates,f$history,
      f$series,d$te,ids,seed,block_limit,as.character(utils::packageVersion("bdynets"))),
      algo="sha256",serializeVersion=2L)
  hashes <- character(length(paths))
  mu <- per_chain <- peak <- NULL
  vmax <- 0
  for(i in seq_along(blocks)){
    message("Forecast block ",i," of ",length(blocks))
    take <- chunk_draws[[i]]
    expected <- if(!is.null(nb))c(nb[blocks[[i]],,drop=FALSE])
    b <- .forecast_block(f,d$te,take,seed,cores,file.path(folder,paths[i]),key,expected)
    weight <- length(take)/length(ids)
    mu <- if(is.null(mu)) b$mean*weight else mu+b$mean*weight
    per_chain <- if(is.null(per_chain)) b$chain_mean*weight else per_chain+b$chain_mean*weight
    peak <- if(is.null(peak)) b$peak else pmax(peak,b$peak)
    vmax <- max(vmax,b$max_variance)
    hashes[i] <- b$sha256
    gc(verbose=FALSE)
  }
  stopifnot(max(abs(apply(per_chain,1:2,mean)/mu-1))<1e-8)
  list(label=cf$matched,likelihood=cf$likelihood,rows=as.integer(d$te),draws=ids,mean=mu,
       chunks=paths,chunk_sha256=hashes,chunk_draws=chunk_draws,
       rate_moments=list(chain_mean=per_chain,max_share=peak/length(ids)/mu,
                         max_variance=vmax))
}

verify_chunks <- function(p,folder) {
  stopifnot(length(p$chunks)>0L,identical(p$chunks,.forecast_names(seq_along(p$chunks))),
            length(p$chunks)==length(p$chunk_sha256),length(p$chunk_draws)==length(p$chunks),
            identical(sort(unlist(p$chunk_draws,use.names=FALSE)),p$draws))
  for(i in seq_along(p$chunks)){
    path <- file.path(folder,p$chunks[i])
    if(!file.exists(path)||!identical(.forecast_sha(path),p$chunk_sha256[i]))
      stop("Missing or altered forecast chunk ",path)
  }
  invisible(TRUE)
}
