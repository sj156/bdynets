# Check the stored panel independently of the source-file reader.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1L])
out <- dirname(normalizePath(script,mustWork=TRUE))
path <- file.path(out,"panel.rds")
manifest <- read.csv(file.path(out,"manifest.csv"))
stopifnot(identical(digest::digest(file=path,algo="sha256"),
                    manifest$sha256[manifest$file=="panel.rds"]))
p <- readRDS(path)
with(p,{
  stopifnot(identical(dim(Y),c(100L,744L)),is.integer(Y), all(Y>=0L),
            identical(rownames(Y),sites$start_station_id),identical(colnames(Y), time),
            all(diff(as.numeric(as.POSIXct(time,tz="America/Chicago")))==3600L),
            identical(rownames(C),rownames(Y)),identical(dimnames(C),dimnames(D)),
            all(C %in% 0:1),all(diag(C)==0L),isSymmetric(C),
            isSymmetric(D),all(diag(D)==0),all(D[C>0]>0),sum(C)==618L,
            sum(eigen(diag(rowSums(C))-C,symmetric=TRUE,only.values=TRUE)$values < 1e-8)==1L)
  d <- sqrt(outer(sites$lat,sites$lat,"-")^2*111.2^2 +
            outer(sites$lon,sites$lon,"-")^2*82.8^2)
  stopifnot(max(abs(D-d))<1e-9)
  nb <- sapply(seq_len(100L),function(i)seq_len(100L) %in% order(d[i,])[2:6])
  stopifnot(all(C==(nb|t(nb))))
  totals <- tapply(colSums(Y),c(rep(0,24),rep(1:4,each=168),rep(5,48)), sum)
  stopifnot(all(totals==c(6900,58429,54199,55249,55711,16062)),
            sum(Y[,25:744])==239650L, sum(Y[,25:744]==0L)==22066L)
  # Reproduce the original screen for pairs with May volumes within a factor of 1.2.
  clock <- as.POSIXlt(time,tz="America/Chicago")
  wd <- which(clock$mon==5L & clock$wday %in% 1:5)
  profile <- t(vapply(0:23,function(h) rowMeans(Y[,wd[clock$hour[wd]==h],drop=FALSE]),numeric(100L)))
  ratio <- outer(sites$n,sites$n,"/")
  keep <- ratio<=1.2 & ratio>=1/1.2 & upper.tri(C)
  rho <- tapply(cor(profile)[keep],C[keep],median)
  stopifnot(max(abs(rho-c(0.8083223,0.8921955)))<1e-7)
  pair <- match(c("CHI00533","CHI00450"),sites$start_station_id)
  stopifnot(all(rowSums(Y[pair,wd])==c(1598,1498)),
            all(rowSums(Y[pair,wd[clock$hour[wd]%in%7:9]])==c(70,367)))
})
cat("Verified panel identity, graph, calendar, totals and June weekday profiles.\n")
