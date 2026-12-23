# Run with Rscript --vanilla check-gate.R or give its path from the parent.
here <- sub("^--file=", "",grep("^--file=",commandArgs(),value=TRUE)[1L])
here <- if (is.na(here)) "." else dirname(normalizePath(here))
source(file.path(here,"gate.R"))
panel <- readRDS(file.path(here,"input","panel.rds"))
C <- unname(panel$C)
D <- unname(panel$D)
n <- nrow(C)
stopifnot(n==100L,sum(C)==618L)
z <- rep(1:10,each=10L)

# A separate dense calculation raises the direct inverse to the third power.
reference <- function(u,v) {
    W <- C * exp(-D/exp(v))
    A <- diag(rowSums(W) + 6/exp(2*u)) - W
    B <- solve(A)
    K <- B %*% B %*% B
    E <- eigen(K,symmetric=TRUE)
    stopifnot(min(E$values)>0)
    root <- tcrossprod(sweep(E$vectors,2,sqrt(E$values),"*"),E$vectors)
    list(K=K,root=root)
}
probability <- function(F) {
    P <- exp(F-apply(F,1L,max))
    P / rowSums(P)
}
likelihood <- function(F,z) sum(log(probability(F)[cbind(seq_along(z),z)]))
prior <- function(u,v,u0) dnorm(u,u0,1,log=TRUE) +
    dgamma(exp(v),shape=.5,rate=.5,log=TRUE) + v
check <- function(g,z) {
    expected <- reference(g$u,g$v)$root %*% g$white
    stopifnot(max(abs(g$field-expected))<1e-8,
              abs(g$ll-likelihood(expected,z))<1e-7)
}
set.seed(31001)
g <- gate_init(panel$C,panel$D,z)
check(g,z)
K0 <- reference(g$u,0)$K
stopifnot(abs(median(cov2cor(K0)[C==1])-.5)<1e-9)
for (v in c(-1,0,.8)) {
    u <- g$u0 + .2*v
    spec <- .gate_spectrum(g,v)
    root <- .gate_transform(spec,u,diag(n))
    stopifnot(max(abs(root-t(root)))<1e-10,
              max(abs(root%*%root-reference(u,v)$K))<1e-9)
}

# Reproduce the three MH decisions from scores evaluated independently.
# Deliberately change a label without refreshing g$ll before each transition.
for (i in 1:8) {
    z[i] <- (z[i] %% 10L) + 1L
    seed <- 4700L+i
    set.seed(seed)
    d <- rnorm(3L)*c(.12,.25,.18)
    proposals <- rbind(c(d[1],0),c(0,d[2]),c(d[3],-d[3]))
    uv <- c(g$u,g$v)
    score <- function(x) {
        F <- reference(x[1],x[2])$root %*% g$white
        likelihood(F,z)+prior(x[1],x[2],g$u0)
    }
    accepted <- logical(3L)
    for (j in 1:3) {
        alt <- uv + proposals[j,]
        accepted[j] <- log(runif(1L)) < score(alt)-score(uv)
        if (accepted[j]) uv <- alt
    }
    set.seed(seed)
    g <- gate_step(g,z)
    stopifnot(identical(g$accepted,accepted),
              max(abs(uv-c(g$u,g$v)))<1e-10)
    check(g,z)
}

# A simultaneous swap leaves probabilities of corresponding labels unchanged.
zswap <- z
zswap[z==1L] <- 8L
zswap[z==8L] <- 1L
h <- gate_swap(g,1L,8L)
check(h,zswap)
stopifnot(identical(gate_swap(h,1L,8L),g))

# Compare each ESS conditional log likelihood difference with a full softmax
# difference, including the case where an expert has no assigned stations.
z[z==10L] <- 9L
for (k in 1:10) {
    offset <- .gate_lse(g$field[,-k])
    conditional <- function(x) sum(plogis(ifelse(z==k,1,-1)*(x-offset),log.p=TRUE))
    change <- g$field
    change[,k] <- rnorm(n)
    diff1 <- likelihood(change,z)-likelihood(g$field,z)
    diff2 <- conditional(change[,k])-conditional(g$field[,k])
    stopifnot(abs(diff1-diff2)<1e-9)
}

elapsed <- system.time(for(i in 1:100) g <- gate_step(g,z))[["elapsed"]]
check(g,z)
cat(sprintf("Divvy graph gate checks passed. log(kappa0) = %.8f. 100 sweeps in %.3f s.\n",g$u0,elapsed))
