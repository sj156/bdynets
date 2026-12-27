# Shared profile and immutable observations. No download or generated panel.
chicago_settings <- function(profile) {
  x <- switch(profile,
    smoke = c(2L, 20L, 10L, 1L, 8L, 8L, 8L, 4L),
    short = c(4L, 400L, 200L, 1L, 80L, 120L, 80L, 24L),
    pilot = c(4L, 15000L, 5000L, 5L, 80L, 120L, 80L, 24L),
    full = c(10L, 12000L, 6000L, 5L, 2000L, 1000L, 1000L, 100L))
  names(x) <- c("chains","iterations","warmup","thin","predictive_draws",
                "path_draws","validation_draws","penalties")
  data.frame(profile=profile, as.list(x), seed=20261212L, block_months=3L)
}

file_hash <- function(path) digest::digest(file=path,algo="sha256")
object_hash <- function(x) digest::digest(x,algo="sha256",serializeVersion=2)
store_rds <- function(x,path) bdynets::bdynets_atomic_write(path,function(p) saveRDS(x,p))
store_csv <- function(x,path) bdynets::bdynets_atomic_write(path,function(p) write.csv(x,p,row.names=FALSE))

chicago_history <- function(y) {
  h <- log1p(t(vapply(seq_len(60L),function(i) colMeans(y[i:(i+11L),]),numeric(ncol(y)))))
  h - mean(h[1:36,])
}

chicago_panel <- function(app,root,settings) {
  folder <- file.path(app,"data")
  hashes <- c(counts_monthly.csv="a8771ef188ddf4e4700e0e878a4c46ab3e7d8224ed95c590bbd95a9f2243958a",
              adjacency_binary.csv="50b985f8012bbee04b12ff94cbd6fa5a8c84d72f79db73b436c1509b68a9811a",
              weights_row_normalized.csv="918886cf9f1431ff8aa21b7abb534af3406ad8685f03756127a666659bb5a731")
  if (!all(vapply(file.path(folder,names(hashes)),file_hash,"")==hashes))
    stop("Chicago input checksum mismatch. Use the original three CSV files.")
  x <- read.csv(file.path(folder,names(hashes)[1]),check.names=FALSE)
  mat <- function(i) as.matrix(read.csv(file.path(folder,names(hashes)[i]),row.names=1,check.names=FALSE))
  y <- as.matrix(x[,-(1:2)])
  A <- mat(2)
  W <- mat(3)
  ids <- sprintf("area_%03d",1:552)
  dates <- as.Date(x$date)
  stopifnot(identical(dates,seq(as.Date("2010-01-01"),by="month",length.out=72L)),
            identical(dim(y),c(72L,552L)),identical(colnames(y),ids),
            all(is.finite(y)),all(y>=0 & y==floor(y)),identical(dimnames(A),list(ids,ids)),
            identical(dimnames(A),dimnames(W)),all(A==t(A)),all(diag(A)==0),all(A %in% 0:1),
            sum(A)==2656L,sum(rowSums(A)>=2)==549L,max(abs(W-A/rowSums(A)))<1e-12,
            all(A[365,c(364,541)]==1),all(colSums(y[13:48,c(364,541)])==47L),
            sum(y[49:60,])==5385L,sum(y[61:72,])==5359L)
  make_x <- function(z) {
    X <- bdynets::gls_lag_predictors(z[13:72,],1:36,z[11:12,],1:2)$X
    never <- colSums(abs(X[1:36,]))==0
    stopifnot(sum(never)==2L)
    X[,never] <- 0
    X
  }
  X <- make_x(y)
  history <- chicago_history(y)
  for (h in 1:2) {
    z <- log1p(y[(13:72)-h,])
    s <- apply(z[1:36,],2,sd)
    expect <- scale(z,center=colMeans(z[1:36,]),scale=ifelse(s==0,1,s))
    expect[,s==0] <- 0
    stopifnot(sum(s==0)==1L,max(abs(X[,(h-1L)*552L+1:552]-expect))<1e-11)
  }
  # Changing a current count and every subsequent count cannot change its inputs.
  for (i in c(37L,49L,60L)) {
    altered <- y
    altered[(i+12L):72,] <- altered[(i+12L):72,]+50L
    stopifnot(all(make_x(altered)[1:i,]==X[1:i,]),
              all(chicago_history(altered)[1:i,]==history[1:i,]))
  }
  panel <- list(raw=y,A=A,dates=dates,X=X,recent=history,hashes=hashes)
  record <- list(settings=settings,hashes=hashes,dates=dates,groups=ids,
                 split=rep(c("history","train","validation","evaluation"),c(12,36,12,12)))
  file <- file.path(root,"data.rds")
  if (file.exists(file)) {
    if (!identical(readRDS(file),record)) stop("Data or schedule changed. Choose a fresh results directory.")
  } else store_rds(record,file)
  message("Checked all three inputs, graph, training transformations and forecast origins.")
  panel
}
