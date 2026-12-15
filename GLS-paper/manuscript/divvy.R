# The workstation default used 450 draws. The paper rescored the same
# frozen fits from 4,500 balanced draws. Never pool these two exports.
archive <- file.path(root,"applications/divvy/workstation/divvy-24-od-202511-202610-workdays.zip")
counts <- read.csv(unz(archive,"counts.csv"))
read_fit <- function(file) readRDS(file.path(here,"inputs",file))
ref <- read("divvy-competitors.csv")
labels <- c("Graph-WaveNet"="Graph WaveNet","STGCN"="STGCN","PNAR1"="PNAR(1)","PNAR2"="PNAR(2)",
            "Ridge-PNAR2"="Ridge PNAR(2)","Threshold-NAR"="Threshold NAR","sa-PGSS"="sa-PGSS")
for(h in c(3,24)) {
  file <- sprintf("divvy-forecast-%dh-4500.rds",h)
  d <- if(h==3) readRDS(file.path(root,"applications/divvy/figures-6-7/inputs",file)) else read_fit(file)
  s <- read_fit(sprintf("divvy-scores-%dh-4500.rds",h))
  aug <- counts[startsWith(counts$timestamp,"2026-08"),]
  stopifnot(identical(aug$timestamp,d$timestamp),d$draws==4500,length(unique(d$ids))==24,
            s$n_rates==4032*4500,s$at_bounds==0)
  y <- as.matrix(aug[d$ids])
  stopifnot(length(y)==4032,identical(dim(y),dim(d$mean)),all(d$pred_lower<=d$pred_upper))
  e <- y-d$mean
  observed <- c(mean(abs(e)),sqrt(mean(e^2)),mean(y>=d$pred_lower & y<=d$pred_upper)*100,
                mean(d$pred_upper-d$pred_lower),mean(abs(rowSums(e))),sqrt(mean(rowSums(e)^2)),
                1-sum(e^2)/sum(rowSums(e)^2))
  saved_metrics <- c(s$scores["route",c(1,2,4,5)],s$scores["total",1:2],s$cross_share)
  vanilla <- calendar[calendar$model=="Vanilla" & calendar$id==paste0("divvy",h),3:5]
  stopifnot(max(abs(observed-saved_metrics))<1e-10,nrow(vanilla)==1,
            max(abs(as.numeric(vanilla)-s$scores["route",1:3]))<1e-10)
  csv(data.frame(s$scores),paste0("divvy-",h,"h"))
  b <- ref[ref$horizon_hours==h,]
  stopifnot(nrow(b)==7,setequal(names(labels),b$method))
  b <- b[match(names(labels),b$method),]
  for(level in c("route","total")) {
    rate <- level=="route"
    v <- rbind(unname(s$scores[level,]),if(rate) as.matrix(b[,3:7]) else cbind(as.matrix(b[,8:9]),matrix(NA,7,3)))
    rounded <- round(v,2)
    ranks <- rounded
    ranks[,4] <- abs(ranks[,4]-95)
    win <- sweep(ranks,2,apply(ranks,2,min,na.rm=TRUE),"==")
    win[,5] <- FALSE
    if(!rate) win[,3:4] <- FALSE
    save_rows(paste0("divvy-",level,h),sapply(1:8,function(i) {
      text <- fmt(v[i,],2)
      text[is.na(v[i,])] <- "---"
      text[is.infinite(v[i,])] <- "$\\infty$"
      text[win[i,]] <- bold(text[win[i,]])
      row(c("GLS / GLSS",labels)[i],text)
    }))
  }
}
coefs <- read_fit("divvy-lag-coefficients.rds")
stopifnot(all(coefs$target=="e01"),all(coefs$lag==1),all(table(coefs$timestamp,coefs$source)==1),
          identical(sort(unique(coefs$timestamp)),counts$timestamp))
monthly <- tapply(coefs$mean_theta,list(substr(coefs$timestamp,1,7),coefs$source),mean)
csv(data.frame(month=rownames(monthly),monthly),"divvy-monthly")
csv(aggregate(mean_theta~source+retained,coefs,mean),"divvy-annual")
