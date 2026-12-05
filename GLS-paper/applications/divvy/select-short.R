out <- commandArgs(TRUE)[1]
rows <- lapply(c("seasonal-clock","history-clock"), function(arm) {
  path <- read.csv(file.path(out,arm,"april-path.csv"))
  p <- path[path$weekday_minimum,]
  stopifnot(nrow(p)==1L)
  data.frame(arm,candidate=p$candidate,rule="minimum",terms=p$n_selected,april_weekday_mae=p$april_weekday_mae)
})
table <- do.call(rbind,rows)
write.csv(table[order(table$april_weekday_mae),],file.path(out,"april-comparison.csv"),row.names=FALSE)
