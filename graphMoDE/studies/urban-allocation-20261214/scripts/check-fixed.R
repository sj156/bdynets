# Fixed-design-within-sweep version I has its own checks in the original study.
# Check version II by rebuilding the candidate designs and physical target.
args <- commandArgs(TRUE)
study <- normalizePath(args[1])
source(file.path(study,"scripts/load-core.R"))
load_urban_core(study,args[2],joint=FALSE)
seed <- function() get0(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
before <- seed()
K <- 4L
Y <- matrix((1:36*7)%%13,6,6)
input <- list(Y=Y,history=matrix((1:24*5)%%7,6,K),ids=1:6)
paths <- lapply(1:K,function(k) matrix(sin(seq_len(7*(k+1)))/5,7,k+1))
d <- c(.81,.88,.96,.997)
n <- 0L
for (model in c("graph","mode")) {
    cfg <- jsonlite::read_json(file.path(study,"config",paste0("v2-",model,".json")),
                               simplifyVector=TRUE)$config
    cfg$K <- K
    w <- if (model=="graph") cos(1:K) else log(1:K/10)
    for (rest in list(c(1L,1L,2L,2L,2L),c(1L,2L,2L,3L,4L))) {
        build <- function(a) {
            z <- c(a,rest)
            state <- c(.gmde_sufficient(Y,z,K),list(Z=z,d=d,theta=paths))
            ctx <- .gmde_urban_candidate_contexts(input,z,cfg)
            .gmde_urban_fullscore_start(input,state,ctx)
        }
        scans <- lapply(1:K,build)
        target <- w+vapply(scans,function(s) {
            value <- 0
            for (k in 1:K) {
                g <- s$state$guides[[k]]
                cx <- s$contexts[[k]]
                eta <- rowSums(cx$F*paths[[k]][-1,,drop=FALSE])
                for (i in which(s$state$Z==k)) value <- value+sum(dpois(Y[i,],exp(eta),log=TRUE))
                value <- value+gmde_transition_log_density(paths[[k]],cx$G,g$innovation_covariance)
            }
            value
        },0)
        for (a in 1:K) for (b in (1:K)[-a]) {
            step <- .gmde_urban_fullscore_site(scans[[a]],1L,w,
                function(n,size,prob) match(b,(1:K)[-a]),function(n) .Machine$double.xmin)
            stopifnot(abs(step$move$log_target_delta-(target[b]-target[a]))<1e-7,
                      step$move$moved,identical(step$scan$contexts,scans[[b]]$contexts),
                      identical(step$scan$state$Z,scans[[b]]$state$Z))
            n <- n+1L
        }
    }
}
stopifnot(n==48L,identical(seed(),before))
cat("Verified 48 fixed-path moves, including empty groups, without sampling.\n")
