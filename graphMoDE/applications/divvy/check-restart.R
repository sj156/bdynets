# Verify three sweeps against the recorded pilot, then serialize the intermediate state.
source("compile.R")
source("fit.R")
for(graph in c(FALSE,TRUE)){
  fit <- readRDS(file.path(Sys.getenv("DIVVY_OUTPUT","results"),if(graph) "graphMoDE-1.rds" else "MoDE-1.rds"))
  init1 <- init(1L,graph)
  s1 <- step(init1)
  checkpoint <- serialize(list(state=s1,rng=.Random.seed),NULL)
  a <- step(step(s1))
  restored <- unserialize(checkpoint)
  assign(".Random.seed",restored$rng,envir=.GlobalEnv)
  b <- step(step(restored$state))
  stopifnot(identical(a,b),identical(a$z,fit$z[3,]),
            identical(a$d,fit$d[3,]),identical(a$stats,fit$stats[3,]))
}
cat("Restored transitions match uninterrupted and saved sweeps.\n")
