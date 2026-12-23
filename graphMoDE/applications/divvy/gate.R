# Exp-W graph allocation kernel for the V5-E-A pilot. Base R only.
# g$white is in the station basis. A symmetric root preserves that basis
# across changes in eigenvector signs, ordering and repeated eigenspaces.
.gate_spectrum <- function(g, v) {
    L <- matrix(0, g$n, g$n)
    L[g$edge] <- -exp(-g$km * exp(-v))
    diag(L) <- -rowSums(L)
    eigen(L, symmetric=TRUE)
}

.gate_transform <- function(spec, u, white) {
    # Unnormalised Matern covariance (6/kappa^2 I + L)^(-3), tau = 1.
    shifts <- 6 * exp(-2*u) + spec$values
    if (any(!is.finite(shifts)) || min(shifts) <= 0)
        stop("Invalid shifted Exp-W spectrum")
    spec$vectors %*% (shifts^(-1.5) * crossprod(spec$vectors, white))
}

.gate_lse <- function(F) {
    high <- F[,1L]
    for (j in 2L:ncol(F)) high <- pmax.int(high, F[,j])
    high + log(rowSums(exp(F - high)))
}

.gate_loglik <- function(F, z) {
    sum(F[cbind(seq_len(nrow(F)),z)] - .gate_lse(F))
}

.gate_logprior <- function(u, v, u0) {
    # log kappa ~ N(u0,1), h ~ Gamma(1/2, rate=1/2), including dh/dv.
    -0.5*(u-u0)^2 + 0.5*(v-exp(v))
}

gate_init <- function(C, D, z) {
    n <- nrow(C)
    stopifnot(is.matrix(C), is.matrix(D), identical(dim(C),dim(D)),
              isSymmetric(C), isSymmetric(D), all(C %in% 0:1),
              all(diag(C)==0), all(is.finite(D)), all(D>=0),
              all(diag(D)==0), any(C==1), all(D[C==1]>0),
              length(z)==n, all(z %in% 1:10))
    edges <- which(C==1)
    g <- list(n=n, edge=edges, km=D[edges], v=0, accepted=rep(FALSE,3L))
    g$spec <- .gate_spectrum(g, 0)
    # Calibrate once using the median adjacent correlation at h = 1 km.
    e <- which(upper.tri(C) & C==1)
    objective <- function(u) {
        s <- (6*exp(-2*u) + g$spec$values)^(-1.5)
        K <- crossprod(s*t(g$spec$vectors))
        median(cov2cor(K)[e]) - 0.5
    }
    g$u0 <- g$u <- uniroot(objective, c(-4,4), tol=1e-10)$root
    g$white <- matrix(rnorm(n*10L),n,10L)
    g$field <- .gate_transform(g$spec, g$u, g$white)
    g$ll <- .gate_loglik(g$field,z)
    g
}

gate_step <- function(g, z) {
    stopifnot(length(z)==g$n, all(z %in% 1:10))
    g$ll <- .gate_loglik(g$field,z)
    # Three symmetric proposals in whitened coordinates. The GP determinant
    # cancels its change of variables, so only the log gate and priors enter.
    steps <- rnorm(3L, sd=c(.12,.25,.18))
    du <- c(steps[1],0, steps[3])
    dv <- c(0,steps[2],-steps[3])
    for (j in 1:3) {
        u <- g$u + du[j]
        v <- g$v + dv[j]
        eig <- if (j==1L) g$spec else .gate_spectrum(g,v)
        F <- .gate_transform(eig,u,g$white)
        ll <- .gate_loglik(F,z)
        delta <- ll - g$ll + .gate_logprior(u,v,g$u0) -
                              .gate_logprior(g$u,g$v,g$u0)
        g$accepted[j] <- log(runif(1L)) < delta
        if (g$accepted[j]) {
            g$u <- u
            g$v <- v
            g$spec <- eig
            g$field <- F
            g$ll <- ll
        }
    }
    # Columnwise elliptical slice sampling. Conditional on all other columns
    # a column has a binary log likelihood with log-sum-exp offset.
    W <- matrix(rnorm(length(g$white)),g$n,10L)
    B <- .gate_transform(g$spec,g$u,W)
    for (k in 1:10) {
        rest <- .gate_lse(g$field[,-k,drop=FALSE])
        sign_z <- ifelse(z==k,1,-1)
        orig <- g$field[,k]
        threshold <- sum(plogis(sign_z*(orig-rest),log.p=TRUE)) + log(runif(1L))
        angle <- runif(1L,0,2*pi)
        left <- angle - 2*pi
        right <- angle
        for (attempt in 1:10000) {
            ca <- cos(angle)
            sa <- sin(angle)
            trial <- orig*ca + B[,k]*sa
            if (sum(plogis(sign_z*(trial-rest),log.p=TRUE)) > threshold) break
            if (attempt==10000L) stop("Elliptical slice bracket exhausted")
            if (angle < 0) left <- angle else right <- angle
            angle <- runif(1L,left,right)
        }
        g$field[,k] <- trial
        g$white[,k] <- g$white[,k]*ca + W[,k]*sa
    }
    g$ll <- .gate_loglik(g$field,z)
    g
}

# Simultaneously permute the corresponding labels in the caller. The gate
# log likelihood is invariant to this joint permutation. gate_step refreshes
# it at entry, including after any intervening single-site reassignments.
gate_swap <- function(g, i, j) {
    stopifnot(length(i)==1L,length(j)==1L,i %in% 1:10,j %in% 1:10)
    g$field[,c(i,j)] <- g$field[,c(j,i)]
    g$white[,c(i,j)] <- g$white[,c(j,i)]
    g
}
