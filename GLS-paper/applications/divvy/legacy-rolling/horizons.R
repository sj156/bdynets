# Score frozen GLSS draws with a fresh eight-step predictive trajectory at each origin.
args <- commandArgs(TRUE)
root <- normalizePath(args[1])
arm <- args[2]
short <- file.path(root,"2026-12-01-divvy-short-rolling")
# Reuse the frozen-fit loader and calendar from the one-step entry point.
src <- readLines(file.path(short,"glss.R"))
start <- match("win <- read.csv(file.path(here,\"april-comparison.csv\"))",src)
end <- grep("^forecast <- function",src)-1L
stopifnot(length(end)==1L,!is.na(start))
revisions <- root
here <- file.path(root,"2026-12-01-divvy-glss-learned-tau")
eval(parse(text=src[start:end]))
ids <- bdynets:::.gls_general_draw_indices(bdynets:::.gls_general_chain_ids(fit), ctrl$predictive_draws,
  bdynets:::method_seed("general prediction",paste(fit$label,0),ctrl))
v <- bdynets:::.gls_general_draw_view(fit,ids,bdynets:::.gls_general_prediction_fields)
stopifnot(ncol(v$final_beta)==1L)
sc <- gls_lag_predictors(unname(Y),train,as.matrix(counts[1:56,-1]),lags)
for (rows in list(may,june)) {
  seqrows <- min(april):max(rows)
  origins <- rows[weekday[rows]]
  # Capture the state before the target is revealed, preserving the standard filter's RNG.
  states <- array(NA_real_,c(length(rows),length(ids),3))
  capture <- function(beta,ref,...) {
    frame <- parent.frame()
    if(frame$tt %in% rows) states[frame$tt-rows[1]+1L,frame$jj,] <<- c(beta,ref$C,ref$m)
    bdynets:::forecast_factor_step(beta,ref,...)
  }
  pred <- bdynets:::predict_general_gls
  environment(pred) <- list2env(list(forecast_factor_step=capture),parent=environment(pred))
  p <- pred(fit,X,Q,Y,rows,setdiff(seqrows,rows),gate,fit$label,0,ctrl)
  one <- apply(p$lambda,1:2,mean)
  stopifnot(all(is.finite(states)))
  # Keep paths inside the scored month, assigning weekdays by first target.
  mu <- array(0,c(length(origins),8,24))
  lagone <- 1L %in% lags
  clean <- X
  if(lagone) clean[,1:24] <- 0
  set.seed(6412)
  for (s in seq_along(ids)) {
    B <- if(is.null(v$B)) NULL else v$B[s,]
    L <- matrix(v$L[s,,],ncol=1)
    des <- bdynets:::.gls_general_prediction_design(clean,Q,pairs,v$alpha[s,],v$gamma[s,,],B,L,gate)
    # Matrices mapping standardized lag-one inputs into the intercept and factor loading.
    bm <- lm <- matrix(0,24,24)
    j <- which(pairs$lag==1)
    ij <- cbind(pairs$source[j],pairs$target[j])
    if(length(j)) {
      if(!is.null(B)) bm[ij] <- B[j]*gate[j]
      lm[ij] <- L[j]*gate[j]
    }
    for(i in seq_along(origins)) {
      t <- origins[i]
      beta <- states[t-rows[1]+1L,s,1]
      C <- states[t-rows[1]+1L,s,2]
      # Reference mean influences variance updates; use the full reference state saved below.
      m <- states[t-rows[1]+1L,s,3]
      prev <- Y[t-1L,]
      discount <- v$discount[s]
      for(h in seq_len(min(8L,max(rows)-t+1L))) {
        k <- t+h-1L
        H <- des$H[k,,1]
        base <- des$base[k,]
        if(lagone) {
          x <- (log1p(prev)-sc$center[1:24])/sc$scale[1:24]
          H <- H+as.numeric(x %*% lm)
          base <- base+as.numeric(x %*% bm)
        }
        beta <- rnorm(1,beta,sqrt((1/discount-1)*C))
        rate <- exp(pmin(12,pmax(-15,base+H*beta)))
        mu[i,h,] <- mu[i,h,]+rate/length(ids)
        if(h<8L) {
          prev <- rpois(24,rate)
          ref <- bdynets:::reference_step(prev,H,base,m,C,discount,backend=ctrl$reference_backend)
          m <- ref$m
          C <- ref$C
        }
      }
    }
  }
  # Standard one-step estimator, already verified against the original daily scores.
  mu[,1,] <- one[origins-rows[1]+1L,]
  result <- do.call(rbind,lapply(c(1,3,8),function(h) {
    o <- which(origins+h-1L<=max(rows))
    err <- sapply(seq_len(h),function(j) rowMeans(abs(mu[o,j,]-Y[origins[o]+j-1L,])))
    data.frame(first=raw[origins[o]],horizon=h,mae=rowMeans(matrix(err,nrow=length(o))))
  }))
  write.csv(result,file.path(short,paste0(arm,"-",month[rows[1]],"-horizons.csv")),row.names=FALSE)
}
