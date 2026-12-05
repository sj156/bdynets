args <- commandArgs(TRUE)
root <- args[1]
model <- args[2]
seed <- as.integer(args[3])
source(file.path(root,"design.R"))
lags <- divvy_lags
library(torch)
source(file.path(root, "../../../../bdynets/R/rolling-neural-models.R"))
torch_set_num_threads(1)
archive <- file.path(root, "divvy-summer-common-inputs.zip")
read_member <- function(name, ...) read.csv(unz(archive, name), check.names=FALSE, ...)
df <- do.call(rbind, lapply(c("training.csv","validation.csv","evaluation.csv"), read_member))
ids <- read_member("edges.csv")$Edge
A <- as.matrix(read_member("A.csv", header=FALSE))
times <- unique(df$timestamp)
stopifnot(identical(df$edge, rep(ids,length(times))), identical(df$timestamp,rep(times,each=24)))
panel <- function(v) matrix(v,ncol=24,byrow=TRUE)
Y <- panel(df$observed)
first <- !duplicated(df$timestamp)
calendar <- cbind(diag(8)[df$slot_0_to_7[first]+1,,drop=FALSE],diag(5)[df$weekday_iso[first],,drop=FALSE])
fit <- function(train, target, epochs, tune) {
  mu <- colMeans(Y[train,])
  sd <- apply(Y[train,],2,stats::sd)
  sd[sd < 1e-6] <- 1
  standardize <- function(v) sweep(sweep(v,2,mu),2,sd,"/")
  x <- array(0,c(length(times),15,24,12))
  for (k in lags) {
    channel <- if (k==56) 2 else 1
    position <- if (k==56) 12 else 13-k
    x[,channel,,position] <- divvy_log_history(panel(df[[paste0("lag_",k)]]), train)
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
epochs <- fit(which(times < "2026-07-16"),which(times >= "2026-07-16" & times < "2026-08"),
              if (args[5]=="smoke") 1 else 35,TRUE)
cat("Selected epochs",epochs,"\n")
cuts <- divvy_refits
result <- lapply(1:3,function(b) {
  target <- which(times>=cuts[b] & times<cuts[b+1])
  pred <- fit(which(times<cuts[b]),target,epochs,FALSE)
  colnames(pred) <- ids
  data.frame(timestamp=times[target],pred,check.names=FALSE)
})
write.csv(do.call(rbind,result),sprintf("%s-%d.csv",model,seed),row.names=FALSE)
