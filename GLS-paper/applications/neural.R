pems_network <- function(panel,job,dest,profile,cores) {
  stopifnot(job %in% c("gwn","stgcn"))
  train_network(panel, if(job=="gwn") "graph-wavenet" else "stgcn",
                if(job=="gwn") 20270911L else 20260911L,
                dest, profile, min(cores,4L))
}

# Shared R torch training for the Chicago and PeMS count panels.
# Inputs have dimensions [target time, feature, location, history].
neural_inputs <- function(panel, target_calendar=FALSE) {
  y <- as.matrix(panel$Y)
  q <- as.matrix(panel$covariates)
  valid <- panel$quality_mask
  if (is.null(valid)) valid <- matrix(TRUE,nrow(y),ncol(y))
  train <- panel$split$train
  stopifnot(identical(dim(y),dim(valid)),all(is.finite(y)),all(is.finite(q)),
            nrow(q)==nrow(y), !anyNA(valid))
  counts <- y[train,,drop=FALSE]
  counts[!valid[train,,drop=FALSE]] <- NA
  center <- colMeans(counts,na.rm=TRUE)
  stopifnot(all(is.finite(center)))
  scale <- apply(counts,2,sd,na.rm=TRUE)
  scale[!is.finite(scale) | scale<1e-6] <- 1
  z <- sweep(sweep(y,2,center),2,scale,"/")
  k <- ncol(z)
  channels <- 1L + ncol(q)*(1L+as.integer(target_calendar))
  batch <- function(rows) {
    stopifnot(all(rows>12L))
    x <- array(0,c(length(rows),channels,k,12L))
    for (h in 1:12) {
      past <- rows-13L+h
      x[,1,,h] <- z[past,,drop=FALSE]
      for(j in seq_len(ncol(q))) {
        x[,1L+j,,h] <- q[past,j]
        if(target_calendar) x[,1L+ncol(q)+j,,h] <- q[rows,j]
      }
    }
    x
  }
  list(batch=batch,channels=channels,center=center,scale=scale,z=z,valid=valid)
}

train_network <- function(panel, method, seed, dest, profile, threads, chicago=FALSE) {
  if (!requireNamespace("torch",quietly=TRUE) || !torch::torch_is_installed())
    stop("Run Rscript GLS-paper/setup_environment.R --neural first.")
  dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  torch::torch_set_num_threads(as.integer(threads))
  device <- if (!chicago && torch::cuda_is_available()) "cuda" else "cpu"
  torch::torch_manual_seed(seed)
  inputs <- neural_inputs(panel,chicago)
  ids <- panel$split
  train <- ids$train[ids$train>12L]
  valid <- ids$validation
  test <- ids$test
  stopifnot(length(train)>0L,max(train)<min(valid),max(valid)<min(test))
  k <- ncol(panel$Y)
  batch_size <- if(chicago) length(train) else 64L
  batches <- function(rows) split(rows,ceiling(seq_along(rows)/batch_size))
  epochs <- switch(profile,smoke=if(chicago) 1L else 2L,pilot=45L,full=180L)
  patience <- if(profile=="pilot") 8L else 24L
  plan <- list(method=method, seed=seed, device=device, epochs=epochs,
               train=length(train), validation=length(valid), test=length(test),
               valid_test_cells=sum(inputs$valid[test,]),channels=inputs$channels,
               nodes=k, torch=as.character(utils::packageVersion("torch")))
  tensor <- function(x) torch::torch_tensor(x,dtype=torch::torch_float(),device=device)
  model <- .rolling_neural_model(method,inputs$channels,as.matrix(panel$graph$A))
  model$to(device=device)
  if (method=="graph-wavenet" && !is.null(panel$graph$W))
    torch::with_no_grad(model$forward_map$copy_(tensor(t(as.matrix(panel$graph$W)))))
  optimizer <- torch::optim_adam(model$parameters,lr=.001,weight_decay=.0001)
  forward <- function(rows) {
    pred <- model(tensor(inputs$batch(rows)))
    pred$select(2L,1L)$select(3L,pred$size(4L))
  }
  predict_rows <- function(rows) {
    model$eval()
    p <- torch::with_no_grad(do.call(rbind,lapply(batches(rows),function(i)
      as.array(forward(i)$cpu()))))
    p <- sweep(sweep(p,2,inputs$scale,"*"),2,inputs$center,"+")
    if(chicago) p[p<1e-6] <- 1e-6
    p
  }
  save_state <- function(state,path) {
    tmp <- tempfile(tmpdir=dest)
    on.exit(unlink(tmp))
    torch::torch_save(state,tmp)
    stopifnot(file.rename(tmp,path))
  }
  checkpoint <- file.path(dest,"training.pt")
  history <- data.frame()
  best <- Inf
  best_epoch <- 0L
  if(file.exists(checkpoint)) {
    saved <- torch::torch_load(checkpoint)
    stopifnot(identical(saved$plan,plan))
    model$load_state_dict(saved$model)
    optimizer$load_state_dict(saved$optimizer)
    history <- as.data.frame(saved$history)
    best_epoch <- saved$best_epoch
    best <- history$validation_MAE[best_epoch]
    weights <- saved$weights
    rm(saved)
  }
  while(nrow(history)<epochs && nrow(history)-best_epoch<patience) {
    epoch <- nrow(history)+1L
    # An epoch-specific stream makes a restart independent of prior RNG consumption.
    set.seed(seed+epoch)
    torch::torch_manual_seed(seed+epoch)
    model$train()
    total <- 0
    for(rows in batches(train[sample.int(length(train))])) {
      mask <- inputs$valid[rows,,drop=FALSE]
      if(!any(mask)) next
      optimizer$zero_grad()
      delta <- forward(rows)-tensor(inputs$z[rows,,drop=FALSE])
      loss <- (delta$abs()*tensor(mask))$sum()/sum(mask)
      total <- total+loss$item()*length(rows)
      loss$backward()
      torch::nn_utils_clip_grad_norm_(model$parameters,5)
      optimizer$step()
    }
    errors <- abs(predict_rows(valid)-panel$Y[valid,,drop=FALSE])
    mae <- mean(errors[inputs$valid[valid,,drop=FALSE]])
    stopifnot(is.finite(mae),is.finite(total))
    if(mae<best-1e-4) {
      best <- mae
      best_epoch <- epoch
      weights <- lapply(model$state_dict(),function(x) x$detach()$clone())
    }
    history <- rbind(history,data.frame(epoch,train_MAE=total/length(train),validation_MAE=mae))
    save_state(list(plan=plan,model=model$state_dict(),optimizer=optimizer$state_dict(),
                    weights=weights,history=as.list(history),best_epoch=best_epoch),checkpoint)
    message(method," seed ",seed," epoch ",epoch," validation MAE ",signif(mae,6))
  }
  model$load_state_dict(weights)
  mu <- predict_rows(test)
  mu[mu<1e-6] <- 1e-6
  stopifnot(identical(dim(mu),c(length(test),k)),all(is.finite(mu)))
  colnames(mu) <- colnames(panel$Y)
  write.csv(history,file.path(dest,"training.csv"),row.names=FALSE)
  saveRDS(c(plan,list(best_epoch=best_epoch)),file.path(dest,"training.rds"))
  mu
}
