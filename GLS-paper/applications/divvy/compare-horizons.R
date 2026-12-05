root <- commandArgs(TRUE)[1]
short <- file.path(root,"2026-12-01-divvy-short-rolling")
rows <- list()
old <- read.csv(file.path(short,"weekday-mae.csv"))
for(arm in c("daily-weekly","recent-daily-weekly")) {
  glss <- if(arm=="daily-weekly") "seasonal-clock" else "history-clock"
  g <- do.call(rbind,lapply(c("05","06"),function(m)
    read.csv(file.path(short,paste0(glss,"-2026-",m,"-horizons.csv")))))
  w <- sapply(20260904:20260906,function(seed) {
    d <- read.csv(file.path(short,paste(arm,seed,sep="-"),"horizons.csv"))
    stopifnot(identical(g[c("first","horizon")],d[c("first","horizon")]))
    d$mae
  })
  for(m in c("05","06")) for(h in c(1,3,8)) {
    sel <- g$horizon==h & (g$first<=1208)==(m=="05")
    row <- data.frame(arm,month=m,horizon=h,origins=sum(sel),glss=mean(g$mae[sel]),wave=mean(w[sel,]))
    if(h==1) {
      prev <- old[old$arm==arm & old$month==as.integer(m),]
      stopifnot(abs(prev$glss-row$glss)<1e-8,abs(prev$wave-row$wave)<1e-5)
    }
    rows[[length(rows)+1L]] <- row
  }
}
scores <- do.call(rbind,rows)
stopifnot(all(is.finite(scores$glss)),all(is.finite(scores$wave)))
write.csv(scores,file.path(root,"rolling-horizon-mae.csv"),row.names=FALSE)
print(scores,row.names=FALSE)
