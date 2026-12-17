# Label/path MH for the lag-only urban experts. No sourcing side effects.
.gmde_transport_native <- function(path, symbol) {
    info <- getNativeSymbolInfo(symbol, PACKAGE=dyn.load(path))
    function(F,S,N,m0,C0,W,values,encode) .Call(info$address,F,S,N,m0,C0,W,values,encode)
}

# Each group has its own fixed dimension. Stack the path by time, including
# time zero. G = I here, as in .gmde_urban_contexts. Never form a dense path
# covariance. B whitens the initial state and successive innovations.
.gmde_transport_system <- function(ctx, guide) {
    p <- ctx$p
    T <- ctx$T
    D <- (T + 1L) * p
    stopifnot(all(ctx$G == diag(p)), identical(dim(ctx$F), c(T,p)),
              identical(dim(guide$innovation_covariance), c(p,p,T)),
              all(is.finite(ctx$config$initial_mean)))
    blocks <- vapply(0:T, function(t) {
        W <- if (t == 0L) ctx$config$initial_covariance else guide$innovation_covariance[,,t]
        as.numeric(t(backsolve(chol(W), diag(p))))
    }, numeric(p*p))
    offsets <- rep((0:T)*p, each=p*p)
    roots <- Matrix::sparseMatrix(i=offsets + rep(seq_len(p), p),
        j=offsets + rep(seq_len(p), each=p), x=as.numeric(blocks), dims=c(D,D))
    diffop <- Matrix::bandSparse(D, k=c(0L,-p),
        diagonals=list(rep(1,D), rep(-1,D-p)))
    B <- Matrix::drop0(roots %*% diffop)
    A <- Matrix::sparseMatrix(i=rep(seq_len(T),each=p), j=p+seq_len(T*p),
        x=as.numeric(t(ctx$F)), dims=c(T,D))
    list(A=A, B=B, Q=Matrix::crossprod(B), prior_mean=rep(ctx$config$initial_mean,T+1L),
         log_root=sum(log(Matrix::diag(B))))
}

# No starting path, labels outside this group, random numbers or warm starts
# enter the Laplace fit. R'R = Q_g + A' diag(rate) A in chronological order.
.gmde_transport_laplace <- function(sys, S, N) {
    mu <- sys$prior_mean
    A <- sys$A
    At <- Matrix::t(A)
    for (iteration in 0:30) {
        if (N == 0L) {
            R <- Matrix::chol(sys$Q, pivot=FALSE)
            decrement <- 0
            break
        }
        rate <- N * exp(as.numeric(A %*% mu))
        stopifnot(all(is.finite(rate)))
        weighted <- Matrix::Diagonal(x=sqrt(rate)) %*% A
        R <- Matrix::chol(sys$Q + Matrix::crossprod(weighted), pivot=FALSE)
        gradient <- as.numeric(At %*% (S - rate) - sys$Q %*% (mu - sys$prior_mean))
        z <- as.numeric(Matrix::solve(Matrix::t(R), gradient))
        decrement <- sum(z*z)
        if (decrement <= 1e-14) break
        if (iteration == 30L) stop("Transport Newton iteration limit.")
        step <- as.numeric(Matrix::solve(R, z))
        de <- as.numeric(A %*% step)
        dw <- as.numeric(sys$B %*% step)
        w <- as.numeric(sys$B %*% (mu - sys$prior_mean))
        # Working with differences avoids subtracting two large log targets.
        for (j in 0:30) {
            h <- 2^(-j)
            gain <- sum(S*h*de - rate*expm1(h*de)) - h*sum(dw*(w + .5*h*dw))
            if (is.finite(gain) && gain >= 1e-4*h*decrement) break
            if (j == 30L) stop("Transport Newton line search failed.")
        }
        mu <- mu + h*step
    }
    list(mu=mu, R=R, log_det_L=-sum(log(Matrix::diag(R))),
         iterations=iteration, decrement=sqrt(decrement))
}

.gmde_transport_encode <- function(map, theta) {
    as.numeric(map$R %*% (as.numeric(t(theta)) - map$mu))
}

.gmde_transport_decode <- function(map, u, p) {
    matrix(map$mu + as.numeric(Matrix::solve(map$R,u)), ncol=p, byrow=TRUE)
}

# log(g/r) retains both normalizers. The two Gaussian (2*pi) constants
# cancel in this group, even though experts have different lag orders.
.gmde_transport_score <- function(log_g, map, u, ell) {
    log_r <- -map$log_det_L - .5*sum(u*u)
    c(ell=ell, log_g=log_g, log_r=log_r, C=ell + log_g - log_r)
}

.gmde_transport_group <- function(total, N, d, ctx, theta=NULL, u=NULL, engine="sparse") {
    stopifnot(xor(is.null(theta), is.null(u)), N >= 0L,
              isTRUE(ctx$config$first_lag == 1L), all(total >= 0),
              N > 0L || all(total == 0))
    times <- length(total) - ctx$T + seq_len(ctx$T)
    S <- total[times]
    ctx$F <- .gmde_urban_design(total, N, times, ctx$p-1L, 1L)
    guide <- .gmde_dynamic_guide(S, N, d, ctx)
    encode <- is.null(u)
    if (encode) stopifnot(identical(dim(theta),c(ctx$T+1L,ctx$p)))
    else stopifnot(length(u)==(ctx$T+1L)*ctx$p)
    if (identical(engine,"block")) {
        stopifnot(all(ctx$G==diag(ctx$p)))
        fit <- urban_transport_block(ctx$F,S,N,ctx$config$initial_mean,
            ctx$config$initial_covariance,guide$innovation_covariance,
            if (encode) as.numeric(t(theta)) else u,encode)
        if (encode) u <- fit$u else theta <- fit$theta
        map <- fit$map
        log_g <- fit$log_g
    } else {
        stopifnot(identical(engine,"sparse"))
        sys <- .gmde_transport_system(ctx, guide)
        map <- .gmde_transport_laplace(sys, S, N)
        if (encode) u <- .gmde_transport_encode(map,theta)
        else theta <- .gmde_transport_decode(map,u,ctx$p)
        w <- as.numeric(sys$B %*% (as.numeric(t(theta)) - sys$prior_mean))
        log_g <- sys$log_root - .5*sum(w*w)
    }
    ell <- 0
    if (N > 0L) {
        eta <- rowSums(ctx$F * theta[-1L,,drop=FALSE])
        ell <- sum(S*eta - N*exp(eta))
    }
    score <- .gmde_transport_score(log_g,map,u,ell)
    stopifnot(all(is.finite(score)))
    if (N == 0L) {
        # Mathematically identical densities. Check the raw calculation
        # before removing roundoff, rather than silently masking a mismatch.
        if (abs(score["C"]) > 1e-7) stop("Empty expert density mismatch.")
        score["C"] <- 0
    }
    list(N=N,S=S,total=total,F=ctx$F,guide=guide,theta=theta,u=u,map=map,score=score)
}

# Both models supply log gate weights for the site. Keep the coordinates
# throughout a scan. A fresh scan must re-encode after any other state update.
.gmde_transport_write <- function(scan, k, g) {
    scan$groups[[k]] <- g
    scan$contexts[[k]]$F <- g$F
    scan$state$N[k] <- g$N
    scan$state$S[k,] <- g$S
    scan$state$guides[[k]] <- g$guide
    scan$state$theta[[k]] <- g$theta
    scan
}

.gmde_transport_start <- function(input, state, contexts, engine="sparse") {
    K <- length(contexts)
    all_y <- cbind(input$history,input$Y)
    stopifnot(K >= 2L, ncol(input$history) >= K, nrow(all_y)==length(state$Z),
              length(state$d)==K, length(state$theta)==K,
              all(state$Z %in% seq_len(K)), all(state$d>0 & state$d<1))
    totals <- .gmde_sufficient(all_y,state$Z,K)
    times <- ncol(input$history)+seq_len(ncol(input$Y))
    stopifnot(length(state$N)==K, all(totals$N==state$N),
              identical(dim(state$S),c(K,ncol(input$Y))),
              all(totals$S[,times,drop=FALSE]==state$S))
    scan <- list(state=state,contexts=contexts,all_y=all_y,groups=vector("list",K),engine=engine)
    for (k in seq_len(K)) {
        stopifnot(contexts[[k]]$p==k+1L, contexts[[k]]$T==ncol(input$Y))
        g <- .gmde_transport_group(totals$S[k,],state$N[k],state$d[k],contexts[[k]],
                                   theta=state$theta[[k]],engine=engine)
        scan <- .gmde_transport_write(scan,k,g)
    }
    scan
}

.gmde_transport_candidates <- function(scan, i, gate) {
    K <- length(scan$groups)
    stopifnot(length(i)==1L, i %in% seq_len(nrow(scan$all_y)),
              length(gate)==K, all(is.finite(gate)))
    a <- scan$state$Z[i]
    other <- seq_len(K)[-a]
    # Only one removal, shared by every non-self candidate.
    change <- function(k, sign) {
        g <- scan$groups[[k]]
        .gmde_transport_group(g$total + sign*scan$all_y[i,], g$N + sign,
                              scan$state$d[k], scan$contexts[[k]], u=g$u, engine=scan$engine)
    }
    next_group <- lapply(seq_len(K), function(k) change(k, if (k==a) -1L else 1L))
    delta <- vapply(seq_len(K), function(k) {
        x <- scan$groups[[k]]
        y <- next_group[[k]]
        c(y$score - x$score, log_J=y$map$log_det_L - x$map$log_det_L)
    }, numeric(5))
    H <- as.numeric(gate) - gate[a]
    H[other] <- H[other] + delta["C",a] + delta["C",other]
    stopifnot(all(is.finite(H)))
    list(a=a, other=other, H=H, delta=delta, groups=next_group)
}

# Fixed callbacks permit evaluation of any directed pair without RNG.
# Keep the raw path target, Jacobian and transformed target separately.
.gmde_transport_site <- function(scan, i, gate, choose, uniform) {
    proposal <- .gmde_transport_candidates(scan,i,gate)
    H <- proposal$H
    a <- proposal$a
    other <- proposal$other
    forward <- .gmde_urban_fullscore_lse(H[other])
    q <- exp(H[other]-max(H[other]))
    j <- choose(length(other),1L,prob=q/sum(q))
    stopifnot(length(j)==1L, j %in% seq_along(other))
    b <- other[j]
    reverse <- .gmde_urban_fullscore_lse(H[-b])
    log_ratio <- forward - reverse
    v <- uniform(1L)
    stopifnot(length(v)==1L, is.finite(v), v>=0, v<1)
    accept <- log(v) < min(0,log_ratio)
    if (accept) {
        scan$state$Z[i] <- b
        for (k in c(a,b)) scan <- .gmde_transport_write(scan,k,proposal$groups[[k]])
    }
    change <- rowSums(proposal$delta[,c(a,b),drop=FALSE])
    move <- list(before=a,proposal=b,moved=accept,log_ratio=log_ratio,log_u=log(v),
                 log_q_forward=H[b]-forward,log_q_reverse=H[a]-reverse,
                 log_joint_delta=unname(gate[b]-gate[a]+change["ell"]+change["log_g"]),
                 log_J=unname(change["log_J"]), log_target_delta=H[b])
    list(scan=scan,move=move,H=H,delta=proposal$delta)
}

# One state-independent, unordered pair. Every pair has positive probability.
# Empty-empty selections remain self loops, with no resampling of the pair.
.gmde_order_pairs <- function(K, adjacent_mass) {
    stopifnot(K >= 2L, is.numeric(adjacent_mass), length(adjacent_mass)==1L,
              is.finite(adjacent_mass), adjacent_mass>=0, adjacent_mass<1)
    pairs <- utils::combn(seq_len(K), 2L)
    q <- (1-adjacent_mass)/ncol(pairs) +
        adjacent_mass * (pairs[2L,]-pairs[1L,]==1L)/(K-1L)
    data.frame(a=pairs[1L,], b=pairs[2L,], q=q)
}

# Applies only to the urban models with exchangeable gate columns / weights
# and common independent discount priors. The group brings its members, gate
# and d. The slot keeps its order, dimension and standardized coordinate u.
.gmde_order_step <- function(scan, model, adjacent_mass, choose, uniform) {
    s <- scan$state
    K <- length(scan$groups)
    pairs <- .gmde_order_pairs(K, adjacent_mass)
    stopifnot(model %in% c("graph","mode"))
    if (model=="graph") {
        stopifnot(identical(dim(s$field), c(length(s$Z),K)), all(is.finite(s$field)))
    } else {
        stopifnot(length(s$pi)==K, all(s$pi>0), abs(sum(s$pi)-1)<1e-12)
    }
    j <- choose(nrow(pairs), 1L, prob=pairs$q)
    stopifnot(length(j)==1L, j %in% seq_len(nrow(pairs)))
    a <- pairs$a[j]
    b <- pairs$b[j]
    keys <- c(a,b)
    log_q <- log(pairs$q[j])
    move <- list(a=a, b=b, n_a=s$N[a], n_b=s$N[b], moved=FALSE,
                 kind=if (all(s$N[keys]>0)) "swap" else "relocate",
                 log_q_forward=log_q, log_q_reverse=log_q)
    if (all(s$N[keys]==0L)) {
        move$kind <- "empty"
        return(list(scan=scan, move=c(move, list(log_joint_delta=0, log_J=0,
                    log_target_delta=0, log_ratio=0, log_u=NA_real_))))
    }

    rebuild <- function(to, from) {
        src <- scan$groups[[from]]
        .gmde_transport_group(src$total, src$N, s$d[from], scan$contexts[[to]],
                              u=scan$groups[[to]]$u, engine=scan$engine)
    }
    ga <- rebuild(a,b)
    gb <- rebuild(b,a)
    old_a <- scan$groups[[a]]
    old_b <- scan$groups[[b]]
    change <- (ga$score-old_a$score) + (gb$score-old_b$score)
    raw <- change[["ell"]] + change[["log_g"]]
    log_J <- (ga$map$log_det_L-old_a$map$log_det_L) +
             (gb$map$log_det_L-old_b$map$log_det_L)
    # C already contains the Jacobian. The reverse uses the very same pair.
    H <- change[["C"]]
    stopifnot(is.finite(H), abs(H-raw-log_J)<1e-7)
    v <- uniform(1L)
    stopifnot(length(v)==1L, is.finite(v), v>=0, v<1)
    move <- c(move, list(log_joint_delta=raw, log_J=log_J, log_target_delta=H,
                         log_ratio=H, log_u=log(v)))
    move$moved <- log(v) < min(0,H)
    if (move$moved) {
        # Mutate only after accepting. Both maps used the pre-move caches.
        from_a <- s$Z==a
        s$Z[s$Z==b] <- a
        s$Z[from_a] <- b
        s$d[keys] <- s$d[rev(keys)]
        if (model=="graph") s$field[,keys] <- s$field[,rev(keys),drop=FALSE]
        else s$pi[keys] <- s$pi[rev(keys)]
        scan$state <- s
        scan <- .gmde_transport_write(scan,a,ga)
        scan <- .gmde_transport_write(scan,b,gb)
    }
    list(scan=scan, move=move)
}

# Keep the original site table intact. The optional final pair move has
# its own record and reuses the updated scan before any d or path refresh.
.gmde_transport_allocation <- function(input,state,contexts,model,choose,uniform,engine="sparse",
                                       order_mass=NULL) {
    K <- length(contexts)
    n <- nrow(input$Y)
    stopifnot(length(model)==1L, model %in% c("graph","mode"))
    if (model=="graph") {
        gate <- state$field
    } else {
        stopifnot(length(state$pi)==K, all(state$pi>0), abs(sum(state$pi)-1)<1e-12)
        gate <- matrix(log(state$pi),n,K,byrow=TRUE)
    }
    stopifnot(identical(dim(gate),c(n,K)),all(is.finite(gate)))
    scan <- .gmde_transport_start(input,state,contexts,engine)
    moves <- vector("list",n)
    # The group terms include the density of theta[0]. Keep the two
    # Jacobians separate from the target in physical coordinates.
    parts <- array(0,c(n,K,7L),dimnames=list(NULL,NULL,c(
        "gate","ell_from","ell_to","log_g_from","log_g_to","log_J_from","log_J_to")))
    for (i in seq_len(n)) {
        step <- .gmde_transport_site(scan,i,gate[i,],choose,uniform)
        scan <- step$scan
        moves[[i]] <- step$move
        a <- step$move$before
        dx <- step$delta
        parts[i,-a,] <- cbind(gate[i,-a]-gate[i,a],
            dx["ell",a],dx["ell",-a],dx["log_g",a],dx["log_g",-a],
            dx["log_J",a],dx["log_J",-a])
    }
    tab <- as.data.frame(do.call(rbind,lapply(moves,unlist,use.names=TRUE)))
    tab$site_id <- input$ids
    tab$before <- as.integer(tab$before)
    tab$proposal <- as.integer(tab$proposal)
    tab$moved <- as.logical(tab$moved)
    stopifnot(identical(tab$before,as.integer(state$Z)),
              max(abs(tab$log_joint_delta+tab$log_J-tab$log_target_delta))<1e-7)
    attr(tab,"score_changes") <- parts
    if (is.null(order_mass))
        return(list(state=scan$state,contexts=scan$contexts,moves=tab))
    order <- .gmde_order_step(scan, model, order_mass, choose, uniform)
    list(state=order$scan$state, contexts=order$scan$contexts, moves=tab, order_move=order$move)
}
