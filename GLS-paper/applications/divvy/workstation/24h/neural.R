args <- commandArgs(TRUE)
root <- args[1]
model <- args[2]
seed <- as.integer(args[3])
source(file.path(root,"design.R"))
lags <- divvy_lags
library(torch)
source(file.path(root, "../../../../bdynets/R/rolling-neural-models.R"))
torch_set_num_threads(1)
source(file.path(root,"24h/data.R"))
times <- ts
calendar <- cbind(diag(8)[as.integer(substr(ts,12,13))%/%3+1,,drop=FALSE],
                  diag(5)[as.integer(format(as.Date(ts),"%u")),,drop=FALSE])
lag_values <- function(k) Yall[origin-(k-1L),,drop=FALSE]
fit <- function(train, target, epochs, tune) {
  mu <- colMeans(Y[train,])
  sd <- apply(Y[train,],2,stats::sd)
  sd[sd < 1e-6] <- 1
  standardize <- function(v) sweep(sweep(v,2,mu),2,sd,"/")
  x <- array(0,c(length(times),15,24,12))
  for (k in lags) {
    channel <- if (k==56) 2 else 1
    position <- if (k==56) 12 else 13-k
    x[,channel,,position] <- divvy_log_history(lag_values(k), train)
  }
  for (j in seq_len(13)) x[,j+2,,] <- calendar[,j]
  x <- torch_tensor(x,dtype=torch_float())
  y <- torch_tensor(standardize(Y),dtype=torch_float())
  set.seed(seed)
  torch_manual_seed(seed)
  net <- .rolling_neural_model(tolower(model),15L,A)
  optimizer <- optim_adam(net$parameters,lr=.001,weight_decay=.0001)
  batches <- function(i) split(i,ceiling(seq_along(i)/32))
  forward <- function(i) net(x[i,,,,drop=FALSE])[,1,,1,drop=FALSE]$reshape(c(length(i),24))
  predict_counts <- function() {
    net$eval()
    p <- with_no_grad(do.call(rbind,lapply(batches(target),function(i) as.array(forward(i)))))
    p <- sweep(sweep(p,2,sd,"*"),2,mu,"+")
    p[p<0] <- 0
    p
  }
  loss <- numeric(epochs)
  for (epoch in seq_len(epochs)) {
    net$train()
    for (i in batches(sample(train))) {
      optimizer$zero_grad()
      (forward(i)-y[i,,drop=FALSE])$abs()$mean()$backward()
      nn_utils_clip_grad_norm_(net$parameters,5)
      optimizer$step()
    }
    if (tune) loss[epoch] <- mean(abs(predict_counts()-Y[target,]))
  }
  if (tune) which.min(loss) else predict_counts()
}
epochs <- fit(train_for(val),val,
              if (args[5]=="smoke") 1 else 35,TRUE)
cat("Selected epochs",epochs,"\n")
cuts <- divvy_refits
result <- lapply(1:3,function(b) {
  target <- which(times>=cuts[b] & times<cuts[b+1])
  pred <- fit(train_for(target),target,epochs,FALSE)
  colnames(pred) <- ids
  data.frame(timestamp=times[target],pred,check.names=FALSE)
})
write.csv(do.call(rbind,result),sprintf("%s-%d.csv",model,seed),row.names=FALSE)
