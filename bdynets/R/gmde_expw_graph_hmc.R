# Fixed-field HMC for an undirected length-weighted road graph at nu=3.
# The conditional mode, curvature, probe calibration, leapfrog and spectral
# Metropolis test are supplied by the original P01 code.
.gmde_expw_road_hmc_geometry <- function(input, cfg, spectrum) {
    D <- input$edge_lengths
    n <- nrow(D)
    stopifnot(isSymmetric(D), all(is.finite(D)), all(D>=0), all(diag(D)==0),
              cfg$nu==3, cfg$tau>0)
    edges <- which(upper.tri(D) & D>0, arr.ind=TRUE)
    # Same reference Fisher information as on the path: Gaussian covariance
    # derivatives whitened at (u0, log h=0), plus the two prior curvatures.
    spec <- function(x) spectrum(input,"Exp-W",exp(x[2]),cfg$nu,cfg$tau,x[1])
    cv <- function(x) {
        s <- spec(x)
        tcrossprod(sweep(s$vectors,2L,sqrt(s$variance),"*"))
    }
    ref <- c(cfg$u0,0)
    s <- spec(ref)
    V <- sweep(s$vectors,2L,sqrt(s$variance),"/")
    derivatives <- vapply(1:2,function(j) {
        delta <- numeric(2); delta[j] <- 1e-4
        d <- (cv(ref+delta)-cv(ref-delta))/(2e-4)
        as.vector(crossprod(V,d%*%V))
    },numeric(n*n))
    fisher <- cfg$K/2*crossprod(derivatives)+diag(c(1,.5))
    list(ids=seq_len(n), edges=edges, distance=D[edges], K=cfg$K,
         nu=cfg$nu, tau=cfg$tau, u0=cfg$u0, fisher=fisher,
         transform=backsolve(chol(fisher),diag(2)))
}

.gmde_expw_road_hmc_target <- function(x, field, differences, graph) {
    # The historical path-specific differences argument is not needed here.
    # Use every real edge, including edges between nonconsecutive node IDs.
    h <- exp(x[2]); a <- 2*graph$nu*exp(-2*x[1])
    if (!all(is.finite(c(a,h))) || min(a,h)<=0) return(NULL)
    ratio <- graph$distance/h
    w <- exp(-ratio)
    dw <- numeric(length(w))
    finite <- is.finite(ratio)
    dw[finite] <- ratio[finite]*w[finite]
    e <- graph$edges
    n <- nrow(field)
    W <- matrix(0,n,n)
    W[e] <- w
    W <- W+t(W)
    A <- -W
    diag(A) <- a+rowSums(W)
    B <- tryCatch(chol(A),error=function(e) NULL)
    if (is.null(B)) return(NULL)
    inv <- chol2inv(B)
    ld <- 2*sum(log(diag(B)))
    # Derivative of log(det(A)) for the log-range and log-bandwidth.
    du <- -2*a*sum(diag(inv))
    dv <- sum(dw*(diag(inv)[e[,1]]+diag(inv)[e[,2]]-2*inv[e]))
    Af <- A%*%field
    AAf <- A%*%Af
    diff_edge <- function(F) F[e[,1],,drop=FALSE]-F[e[,2],,drop=FALSE]
    q <- sum(Af*AAf)
    qv <- sum(dw*rowSums(2*diff_edge(field)*diff_edge(AAf)+diff_edge(Af)^2))
    scale <- .5/graph$tau^2
    weight <- graph$K*graph$nu/2
    lp <- weight*ld-scale*q-(x[1]-graph$u0)^2/2+(x[2]-h)/2
    grad <- c(weight*du+6*a*scale*sum(Af^2)-(x[1]-graph$u0),
              weight*dv-scale*qv+(1-h)/2)
    if (!all(is.finite(c(lp,grad)))) return(NULL)
    list(logp=lp,grad=grad)
}

.gmde_expw_road_time_adaptation <- function(target=.4) {
    # The wall-time cutoff makes the number of warmup sweeps known only at
    # freeze time. Average exactly the last 20% of warmup log multipliers.
    history <- numeric(2048L)
    count <- 0L
    current <- 0
    frozen <- FALSE
    list(value=function(iteration) exp(current),
         adapt=function(iteration,probability) {
             if (frozen) return(invisible(NULL))
             stopifnot(iteration==count+1L)
             gain <- .38/(1+iteration/16)^.62
             current <<- min(log(2.5),max(log(.4),current+gain*(probability-target)))
             count <<- count+1L
             if (count>length(history)) length(history) <<- 2L*length(history)
             history[count] <<- current
         },
         freeze=function() {
             stopifnot(!frozen,count>=1L)
             current <<- mean(history[seq.int(floor(.8*count)+1L,count)])
             frozen <<- TRUE
         })
}

.gmde_expw_road_hmc_kernel <- function(input, cfg, legacy) {
    # Bind general-graph geometry and force only inside this kernel. Other
    # kernels in the process keep their original path methods and adaptation.
    env <- new.env(parent=legacy)
    for (name in c(".gmde_expw_conditional_graph_kernel",
                   ".gmde_hmc_conditional_metric",".gmde_expw_hmc_move")) {
        fun <- get(name,envir=legacy)
        environment(fun) <- env
        assign(name,fun,envir=env)
    }
    schedule <- .gmde_expw_road_time_adaptation(.4)
    env$.gmde_hmc_warmup_multiplier <- function(warmup,target) schedule
    env$.gmde_expw_hmc_target <- .gmde_expw_road_hmc_target
    env$.gmde_expw_hmc_geometry <- function(input,cfg)
        .gmde_expw_road_hmc_geometry(input,cfg,legacy$.gmde_dynamic_spectrum)
    transition <- env$.gmde_expw_conditional_graph_kernel(input,cfg,list(target=.4))
    list(step=transition,freeze=schedule$freeze)
}
