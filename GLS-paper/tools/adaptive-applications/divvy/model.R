# Source inputs.R and applications/divvy/gls/design.R before calling divvy_input.
divvy_input <- function(name, data_root) {
 stopifnot(name %in% tolower(month.abb[1:10]))
 a <- divvy_panel(data_root)
 end <- as.Date(sprintf('2026-%02d-01',match(name,tolower(month.abb))))
 start <- seq(end,by="-1 month",length.out=3L)[3L]
 nextmonth <- seq(end,by="1 month",length.out=2L)[2L]
 day <- as.Date(a$clock)
 idx <- which(a$weekday & day>=start & day<nextmonth)
 Y <- a$y[idx,];time <- a$clock[idx];tr<-which(day[idx]<end);te<-which(day[idx]>=end)
 Q <- model.matrix(~factor(substr(time,12,13))+factor(format(as.Date(time),"%u")))[,-1,drop=FALSE]
 lags <- c(1L,2L,3L,4L,8L,56L)
 lag_counts <- setNames(lapply(lags,function(h) a$y[idx-h,,drop=FALSE]),as.character(lags))
 graph <- gls_graph(data.frame(name=colnames(Y)),a$A)
 stopifnot(min(idx)>56L, ncol(Q)==11L, all(diff(idx)>0),
           all(diff(c(tr,te))==1L), ncol(Y)==24L)
 pairs <- pilot_pairs(graph,lags)
 stopifnot(nrow(pairs)==636L)
 list(name=name, Y=Y, graph=graph, Q=Q, tr=tr, te=te, time=time,
      pairs=pairs, lag_counts=lag_counts)
}

# Only shared network information available as of each one-step origin.
divvy_clock <- function(d) {
  Q <- d$Q
  hr <- as.integer(substr(d$time,12,13))
  wd <- as.integer(format(as.Date(d$time),"%u"))
  am <- hr==6; pm <- hr==15
  # Separate reduced Monday/Friday commute profiles, regularized across routes.
  Q <- cbind(Q,mon_am=(wd==1)*am,mon_pm=(wd==1)*pm,fri_am=(wd==5)*am,fri_pm=(wd==5)*pm)
  # Log network demand relative to the usual count for the observed slot.
  # Each value uses a completed lagged bin, and centers are training-only.
  shock <- function(lag){
    z <- log(rowSums(d$lag_counts[[as.character(lag)]])+10)
    base <- tapply(z[d$tr],hr[d$tr],mean)
    as.numeric(z - base[as.character(hr)])
  }
  x <- shock(1)
  # Limit trainable cross-route variability by scaling realized anomalies.
  # No Sunday-to-Monday lag-one effect at midnight.
  gates <- cbind(morning=am,late_morning=hr==9,noon=hr==12,afternoon=pm,
                 evening=hr==18,night=hr==21)
  Q <- cbind(Q,gates*x,pm_morning=shock(3)*pm)
  Q
}

# Forecast the level separately within each three-hour slot.
# Fit on the expanding history ending immediately before t.
divvy_total <- function(d) {
  y <- rowSums(d$Y)
  lag <- sapply(d$lag_counts, rowSums)
  slot <- as.integer(substr(d$time,12,13))
  dow <- as.integer(format(as.Date(d$time),"%u"))
  D <- diag(5L)[dow,]
  point <- function(t) {
    j <- seq_len(t-1L)
    j <- j[slot[j]==slot[t]]
    h <- slot[t]
    recent <- if(h==0) c("8","56") else if(h==3) c("1","8","56") else
              if(h<=9) c("1","2","8","56") else c("1","2","3","8","56")
    J <- c(j,t)
    x <- lag[J,recent,drop=FALSE]
    x <- sweep(x,2,colMeans(x[-length(J),,drop=FALSE])+10,"/")
    z <- y[j]/mean(y[j])
    x <- sweep(x,2,colMeans(x[-length(J),,drop=FALSE]))
    U <- cbind(1,D[J,],x)
    reg <- c(0,rep(3,5),ifelse(recent=="1",.25,1.5))
    X <- U[-nrow(U),,drop=FALSE]
    w <- rep(1,length(j))
    for (iter in seq_len(5L)) {
      b <- solve(crossprod(X,w*X)+diag(reg),crossprod(X,z*w))
      e <- abs(z - c(X %*% b))
      w <- pmin(1,max(.10,1.5*median(e))/pmax(e,1e-8))
    }
    pmax(.5,sum(U[nrow(U),]*b)*mean(y[j]))
  }
  vapply(d$te,point,numeric(1))
}

# Apply the identical correction to any method's time-by-route point predictions.
# The realized total and counts in a slot update only later forecasts.
divvy_allocate <- function(d,mu,target=divvy_total(d)) {
  stopifnot(identical(dim(mu),c(length(d$te),ncol(d$Y))), all(is.finite(mu)),
            all(mu>=0),all(rowSums(mu)>0),length(target)==length(d$te),
            all(is.finite(target)),all(target>0))
  slot <- as.integer(substr(d$time[d$te],12,13))%/%3L+1L
  O <- E <- matrix(0,8L,ncol(mu))
  out <- mu
  for(i in seq_len(nrow(mu))) {
    j <- slot[i]
    s <- mu[i,]/sum(mu[i,])
    z <- s*(100+O[j,])/(100+E[j,])
    out[i,] <- target[i]*z/sum(z)
    observed <- d$Y[d$te[i],]
    O[j,] <- .85*O[j,]+observed
    E[j,] <- .85*E[j,]+sum(observed)*s
  }
  stopifnot(max(abs(rowSums(out)-target))<1e-8)
  out
}

# Divvy application design. Each slot has separate total regression parameters.
divvy_demand <- function(d,decay=1,size=12) {
  h <- as.integer(substr(d$time,12,13))
  w <- as.integer(format(as.Date(d$time),"%u"))
  x <- sapply(d$lag_counts[c("1","2","3","8","56")],rowSums)
  for (s in unique(h)) {
    i <- which(h==s)
    ref <- intersect(i,d$tr)
    x[i,] <- sweep(x[i,,drop=FALSE],2,colMeans(x[ref,,drop=FALSE])+10,"/")
  }
  x[h==0,1] <- 0
  x[h<=3,2] <- 0
  x[h<=9,3] <- 0
  list(slot=h,x=cbind(diag(5)[w,],x),size=size,decay=decay,
       penalty=c(rep(3,5),.25,1.5,1.5,1.5,1.5))
}

# A single estimated slope for recent same-slot log shares relative to
# a slower moving background. Both states start empty, including in training.
divvy_memory <- function(d) {
  h <- as.integer(substr(d$time,12,13))%/%3L+1L
  k <- ncol(d$Y)
  a <- b <- matrix(0,8L,k)
  X <- d$Y*0
  for (i in seq_len(nrow(X))) {
    j <- h[i]
    slow <- (b[j,]+1)/(sum(b[j,])+k)
    # A 100-trip reserve shrinks low-volume routes toward their background.
    X[i,] <- log((a[j,]+100)/(sum(a[j,])*slow+100))
    a[j,] <- .85*a[j,]+d$Y[i,]
    b[j,] <- b[j,]+d$Y[i,]
  }
  X
}
