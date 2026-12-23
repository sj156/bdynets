code <- c(readLines('pilot.cpp'),readLines('predict.inc'))
code <- sub('"include/trigamma.h"',paste0('"',normalizePath('include/trigamma.h'),'"'),code,fixed=TRUE)
Rcpp::sourceCpp(code=paste(code,collapse="\n"),cacheDir=file.path(tempdir(),"v5pred"))
quadrature <- function(n){
 J <- matrix(0,n,n)
 J[cbind(2:n,1:(n-1L))] <- sqrt(1:(n-1L))
 e <- eigen(J+t(J),symmetric=TRUE)
 x <- e$values
 p0 <- 1
 p1 <- x
 total <- 1+x^2
 for(i in 2:(n-1L)){
   p2 <- (x*p1-sqrt(i-1)*p0)/sqrt(i)
   total <- total+p2^2
   p0 <- p1
   p1 <- p2
 }
 cbind(x,1/total)
}
