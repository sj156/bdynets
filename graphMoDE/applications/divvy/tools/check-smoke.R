# Verify short paired runs and test the first predictive step. No pilot claims.
source("fit.R")
source("compile-prediction.R")
gh <- quadrature(61L)
out <- Sys.getenv("DIVVY_OUTPUT","tests")
for (j in 1:4) {
    same <- NULL
    for (method in c("graphMoDE","MoDE")) {
        fit <- readRDS(file.path(out,paste0(method,"-",j,".rds")))
        h <- fit$meta$hash
        stopifnot(identical(h,vapply(names(h),function(f)digest::digest(file=f,algo="sha256"),"")),
                  fit$meta$chain==j,fit$meta$method==method,fit$meta$warmup==6L,fit$i==12L,
                  identical(names(fit$snap),as.character(7:12)),identical(fit$meta$ids,rownames(Y)))
        if (!is.null(same)) stopifnot(identical(same,fit$initial_z))
        same <- fit$initial_z
        for (i in 7:12) {
            a <- fit$snap[[as.character(i)]]
            z <- fit$z[i,]
            ll <- sum(dpois(train,exp(t(a[,z])),log=TRUE))
            stopifnot(abs(ll-fit$stats[i,"logLik"])<1e-6)
        }
        x <- future_rates(panel$Y[,1:193],168L,z,fit$d[i,],a,m0,gh)
        stopifnot(all(is.finite(x$pred)),all(x$pred>0),all(is.finite(x$logp)))
    }
}
message("Passed all eight smoke checks, matched starts, likelihoods and first forecast. No pilot results were generated.")
