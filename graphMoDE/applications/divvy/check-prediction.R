source('compile-prediction.R')
source('fit.R')
gh <- quadrature(61L)
# Direct numerical integration over the scalar Gaussian random effect.
for(x in list(c(-2,.035,0,15),c(1.1,.42,51,12),c(1,.02,140,1),c(-1,.5,0,1),c(3,.05,6,5))){
  mu <- x[1];v <- x[2];s <- x[3];n <- x[4]
  lt <- function(a)dnorm(a,mu,sqrt(v),log=TRUE)+dpois(s,n*exp(a),log=TRUE)
  shift <- optimize(lt,c(-12,12),maximum=TRUE)$objective
  I <- sapply(0:2,function(p)integrate(function(a) (a^p)*exp(lt(a)-shift),-12,12,rel.tol=1e-10,subdivisions=1000)$value)
  exact <- c(I[2]/I[1],I[3]/I[1]-(I[2]/I[1])^2,shift+log(I[1]))
  err <- max(abs(check_tilt(mu,v,s,n,gh)-exact))
  print(err)
  stopifnot(err<1e-6)
}
# Changing a target count cannot affect any past or contemporary predictive distribution.
run <- readRDS(file.path(Sys.getenv("DIVVY_OUTPUT","results"),"graphMoDE-1.rds"))
one <- function(Y,rule=gh)future_rates(Y,168L,run$z[2010,],run$d[2010,],run$snap[['2010']],m0,rule)
data0 <- panel$Y[,1:360]
a <- one(data0)
for(t in c(1,50,167)){
  modified <- data0;modified[,192+t] <- modified[,192+t]+10L
  b <- one(modified)
  for(nm in c('pred','mu','v'))stopifnot(identical(a[[nm]][,1:t],b[[nm]][,1:t]))
  stopifnot(max(abs(a$pred[,t+1L]-b$pred[,t+1L]))>1e-6)
}
fine <- one(data0,quadrature(121L))
print(sapply(names(a),function(nm)max(abs(a[[nm]]-fine[[nm]]))))
stopifnot(max(abs(a$pred-fine$pred))<1e-5,max(abs(a$logp-fine$logp))<1e-5)
cat("Future-value perturbation and quadrature checks passed.\n")
