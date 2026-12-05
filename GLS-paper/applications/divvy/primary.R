out <- commandArgs(TRUE)[1]
short <- file.path(out,"2026-12-01-divvy-short-rolling")
candidates <- c("daily-weekly","recent-daily-weekly")
glss <- read.csv(file.path(out,"2026-12-01-divvy-glss-learned-tau","april-comparison.csv"))
best <- glss$arm[which.min(glss$april_weekday_mae)]
daily <- read.csv(file.path(short,paste0(best,"-daily.csv")))
daily <- daily[daily$weekday,]
selected <- lapply(20260904:20260906,function(seed) {
  folders <- file.path(short,paste(candidates,seed,sep="-"))
  april <- vapply(folders,function(folder) {
    path <- read.csv(file.path(folder,"april-epoch-mae.csv"))
    stopifnot(nrow(path)==200, all(is.finite(path$weekday_mae)))
    min(path$weekday_mae)
  },numeric(1))
  i <- which.min(april)
  wave <- read.csv(file.path(folders[i],"test-daily.csv"))
  wave <- wave[wave$weekday==1L,]
  stopifnot(identical(wave$date,daily$date),nrow(wave)==43)
  data.frame(seed,glss_arm=best,wave_arm=candidates[i],glss_april=min(glss$april_weekday_mae),
    wave_april=unname(april[i]),date=daily$date,glss_mae=daily$glss_mae,wave_mae=wave$mae)
})
results <- do.call(rbind,selected)
summary <- aggregate(cbind(glss_mae,wave_mae) ~ seed + glss_arm + wave_arm + glss_april + wave_april + month,
  transform(results,month=substr(date,1,7)),mean)
write.csv(summary,file.path(out,"april-selected-results.csv"),row.names=FALSE)
