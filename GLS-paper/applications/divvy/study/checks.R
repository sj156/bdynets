# No fitting. Check the design against the frozen data and try perturbing future counts.
source("scripts/design.R")


library(bdynets)
p <- divvy_panel()
jobs <- divvy_plan("publication")
stopifnot(nrow(jobs)==6L,!anyDuplicated(jobs$job),!anyDuplicated(jobs$seed))
for(i in seq_len(nrow(jobs))) {
  j <- jobs[i,]
  s <- divvy_spec(p,j)
  d <- s$d
  if(j$window=="annual") next
  stopifnot(all(abs(colMeans(d$X[d$train,]))<1e-7))
  k <- length(d$test)%/%2L
  changed <- p
  after <- changed$clock>d$origin[k]
  changed$y[after,] <- changed$y[after,]+1000L
  r <- divvy_data(changed,j$window,j$horizon,j$model)
  stopifnot(identical(r$X[seq_len(d$test[k]),],d$X[seq_len(d$test[k]),]),
            identical(r$Y[seq_len(d$cut[k]),],d$Y[seq_len(d$cut[k]),]),
            !identical(r$Y[d$test[k],],d$Y[d$test[k],]))
}
for(h in c(3L,24L)) {
  d <- divvy_data(p,"aug",h,"dynamic-graph")
  stopifnot(identical(d$lags,if(h==3L) c(1L,2L,3L,4L,8L,56L) else c(8L,9L,10L,11L,15L,63L)))
  for(i in seq_along(d$lags)) {
    raw <- log1p(p$y[match(d$times,p$clock)-d$lags[i],])
    x <- scale(raw,center=colMeans(raw[d$train,]),scale=apply(raw[d$train,],2,sd))
    stopifnot(max(abs(d$X[,(i-1L)*24L+1:24]-x))<1e-11)
  }
}
for(i in c(1L,3L,5L)) {
  a <- divvy_spec(p,jobs[i,])
  b <- divvy_spec(p,jobs[i+1L,])
  stopifnot(identical(a$pairs,b$pairs),identical(a$d,b$d),identical(a$aff,b$aff),
            is.null(a$ctrl$baseline_pooling),identical(b$ctrl$baseline_pooling,"adaptive"))
}
message("All six designs, training transformations and forecast-origin checks passed.")
