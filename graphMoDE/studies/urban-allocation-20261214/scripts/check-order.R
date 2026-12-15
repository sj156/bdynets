# Fixed four-expert panel for both gates. No sampler, RNG draws or archived states.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
study <- normalizePath(args[1])
source(file.path(study,"scripts/load-core.R"))
load_urban_core(study,args[2])
models <- c("graph","mode")
regs <- setNames(lapply(models,function(m)
    jsonlite::read_json(file.path(study,"config",paste0("v4-",m,".json")),simplifyVector=TRUE)),models)
rng <- function() get0(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
before <- rng()
# Build an independent physical-density reference including time zero,
# individual observations and all innovations. Equal slot dimensions on
# both sides let us drop constants that depend only on slot dimension.
physical <- function(scan,k) {
    g <- scan$groups[[k]]
    ctx <- scan$contexts[[k]]
    th <- scan$state$theta[[k]]
    members <- which(scan$state$Z==k)
    n <- length(members)
    yy <- ctx$Y[members,,drop=FALSE]
    total <- colSums(scan$all_y[members,,drop=FALSE])
    S <- colSums(yy)
    h <- length(total)-ctx$T
    level <- if (n) log1p(total/n) else numeric(length(total))
    F <- cbind(1,sapply(seq_len(k),function(l) level[h+seq_len(ctx$T)-l]))
    cfg <- ctx$config
    w <- gmde_discount_guide(S,n,F,ctx$G,cfg$initial_mean,cfg$initial_covariance,
                              scan$state$d[k],cfg$adjustment)$innovation_covariance
    stopifnot(all(g$total==total),all(g$S==S),g$N==n,scan$state$N[k]==n,
              all(scan$state$S[k,]==S),all(g$F==F),all(ctx$F==F),
              identical(th,g$theta),identical(scan$state$guides[[k]],g$guide),
              max(abs(g$guide$innovation_covariance-w))<1e-12)
    eta <- rowSums(F*th[-1L,,drop=FALSE])
    obs <- if (n) sum(dpois(yy,rep(exp(eta),each=n),log=TRUE)) else 0
    init <- sum(dnorm(th[1L,],cfg$initial_mean,sqrt(diag(cfg$initial_covariance)),log=TRUE))
    obs+init+gmde_transition_log_density(th,ctx$G,w)
}
fixed <- function(idx,probability) {
    force(idx);force(probability)
    function(n,size,prob) {
        stopifnot(n==length(probability),size==1L,max(abs(prob-probability))<1e-14)
        idx
    }
}
start <- function(input,s,cfg,engine) {
    .gmde_transport_start(input,s,.gmde_urban_candidate_contexts(input,s$Z,cfg),engine)
}
# Central differences of the actual map in chronological path coordinates.
# The map is affine at fixed Z,d. Use this only on the small panel.
jacobian <- function(input,scan,cfg,model,keys,choose) {
    path <- function(s) unlist(lapply(s$theta[keys],function(y)as.numeric(t(y))))
    x <- path(scan$state)
    forward <- function(x) {
        s <- scan$state
        pos <- 0L
        for (k in keys) {
            n <- length(s$theta[[k]])
            s$theta[[k]] <- matrix(x[pos+seq_len(n)],ncol=k+1L,byrow=TRUE)
            pos <- pos+n
        }
        sc <- start(input,s,cfg,scan$engine)
        path(.gmde_order_step(sc,model,.5,choose,function(n)0)$scan$state)
    }
    basis <- diag(length(x))*.01
    J <- vapply(seq_along(x),function(i)
        (forward(x+basis[,i])-forward(x-basis[,i]))/.02,numeric(length(x)))
    as.numeric(determinant(J,logarithm=TRUE)$modulus)
}
# Compare the carried gate, discount and their symmetries independently.
# For the shared graph covariance, the field prior depends on FF' only.
gate_check <- function(x,y,model,perm) {
    stopifnot(all(y$Z==perm[x$Z]),all(y$d==x$d[perm]),all(y$N==x$N[perm]),
              all(y$S==x$S[perm,,drop=FALSE]),
              identical(outer(x$Z,x$Z,"=="),outer(y$Z,y$Z,"==")))
    if (model=="graph") {
        stopifnot(all(y$field==x$field[,perm,drop=FALSE]),
                  max(abs(tcrossprod(x$field)-tcrossprod(y$field)))<1e-9)
        logp <- function(z) sum(z$field[cbind(seq_along(z$Z),z$Z)] -
                                log(rowSums(exp(z$field))))
    } else {
        stopifnot(all(y$pi==x$pi[perm]))
        logp <- function(z) sum(log(z$pi[z$Z]))
    }
    abs(logp(y)-logp(x))
}
verify <- function(input,s,cfg,model,engine,fixture=FALSE) {
    orig <- start(input,s,cfg,engine)
    K <- cfg$K
    kk <- seq_len(K)
    old <- vapply(kk,function(k)physical(orig,k),numeric(1))
    pair <- t(utils::combn(kk,2L))
    pr <- .5/choose(K,2) + .5*(abs(pair[,1]-pair[,2])==1L)/(K-1L)
    stopifnot(abs(sum(pr)-1)<1e-14,all(pr>0))
    cases <- c(relocate=0,swap=0,empty=0,rejected=0)
    err <- c(inverse=0,gate=0,physical=0,J_identity=0,J_reverse=0,balance=0,finite_diff=0)
    for (j in seq_len(nrow(pair))) {
        keys <- pair[j,]
        perm <- kk
        perm[keys] <- rev(keys)
        pick <- fixed(j,pr)
        # 0 forces evaluation of the candidate map even if the score is tiny.
        test <- function(scan,v)
            .gmde_order_step(scan,model,.5,pick,function(n) v)
        f <- test(orig,0)
        h <- f$move
        stopifnot(all(c(h$a,h$b)==keys),abs(h$log_q_forward-log(pr[j]))<1e-14)
        kind <- c("empty","relocate","swap")[1L+sum(s$N[keys]>0)]
        stopifnot(identical(h$kind,kind))
        cases[kind] <- cases[kind]+1
        if (kind=="empty") {
            stopifnot(!h$moved,is.na(h$log_u),identical(orig,f$scan))
            next
        }
        y <- f$scan$state
        stopifnot(h$moved,identical(y$theta[-keys],s$theta[-keys]),
                  identical(f$scan$groups[-keys],orig$groups[-keys]),
                  identical(y$guides[-keys],orig$state$guides[-keys]))
        err["gate"] <- max(err["gate"],gate_check(s,y,model,perm))
        # Re-encode using only the proposed physical state; discard cached u.
        fresh <- start(input,y,cfg,engine)
        r <- test(fresh,0)
        z <- r$scan$state
        back <- r$move
        stopifnot(r$move$moved,all(z$Z==s$Z),all(z$d==s$d),all(z$N==s$N),
                  all(z$S==s$S),identical(z$pi,s$pi),identical(z$field,s$field),
                  identical(z$guides,orig$state$guides),identical(r$scan$contexts,orig$contexts))
        err["inverse"] <- max(err["inverse"],abs(unlist(z$theta)-unlist(s$theta)))
        delta <- sum(vapply(keys,function(k)physical(f$scan,k)-old[k],numeric(1)))
        err["physical"] <- max(err["physical"],abs(delta-h$log_joint_delta))
        err["J_identity"] <- max(err["J_identity"],abs(delta+h$log_J-h$log_target_delta))
        err["J_reverse"] <- max(err["J_reverse"],abs(h$log_J+back$log_J))
        err["balance"] <- max(err["balance"],abs(h$log_q_forward+min(0,h$log_ratio)-
                        (delta+h$log_J+back$log_q_forward+min(0,back$log_ratio))))
        stopifnot(back$log_q_forward==h$log_q_reverse,back$log_q_reverse==h$log_q_forward)
        if (fixture && engine=="block") {
            fd <- jacobian(input,orig,cfg,model,keys,pick)
            err["finite_diff"] <- max(err["finite_diff"],abs(fd-h$log_J))
        }
        # A reject must preserve all fields, including the cached design.
        for (sc in list(orig,fresh)) {
            decision <- test(sc,.5)
            stopifnot(decision$move$moved==(log(.5)<min(0,decision$move$log_ratio)))
            if (!decision$move$moved) {
                stopifnot(identical(sc,decision$scan))
                cases["rejected"] <- cases["rejected"]+1
            }
        }
    }
    stopifnot(all(cases>0),max(err)<1e-7)
    c(cases,err)
}

# Sparse and native implementations share the same two-slot update.
tiny <- list(ids=1:5,Y=rbind(c(1,4,3),c(5,3,2),c(2,2,1),c(0,0,0),c(3,4,5)),
             history=matrix((1:20*7L)%%9L,5L,4L))
z0 <- c(1L,1L,1L,3L,1L)
s0 <- c(.gmde_sufficient(tiny$Y,z0,4L),list(Z=z0,d=c(.803,.89,.94,.993),
   theta=lapply(1:4,function(k)cbind(log(2)+.03*sin(0:3+k),
        outer(0:3,seq_len(k),function(i,j).02*cos(i+j))))))
for (bad in list(-.1,1,NA,NaN,c(.4,.5))) {
    stopifnot(inherits(try(.gmde_order_pairs(4L,bad),silent=TRUE),"try-error"))
}
stopifnot(all(.gmde_order_pairs(4L,0)$q==1/6))
rows <- list()
for (model in models) {
    cfg <- regs[[model]]$config
    cfg$K <- 4L
    s <- s0
    if (model=="graph") s$field <- outer(1:5,1:4,function(i,j)sin(i*j/3))
    else s$pi <- (1:4)/10
    for (eng in c("block","sparse")) {
        rows[[paste(model,eng)]] <- verify(tiny,s,cfg,model,eng,TRUE)
    }
    # Exercise the optional hook with a fixed list of site proposals. Keep
    # the original site scores and decisions, including the legacy API.
    ctx <- .gmde_urban_candidate_contexts(tiny,s$Z,cfg)
    first <- function(n,size,prob) 1L
    zero <- function(n) 0
    base <- .gmde_transport_allocation(tiny,s,ctx,model,first,zero,"block")
    active <- .gmde_transport_allocation(tiny,s,ctx,model,first,zero,"block",order_mass=.5)
    replay <- .gmde_order_step(start(tiny,base$state,cfg,"block"),model,.5,first,zero)
    stopifnot(identical(names(base),c("state","contexts","moves")),
              identical(active$moves,base$moves),active$order_move$moved,
              identical(active$state$Z,replay$scan$state$Z),
              identical(active$contexts,replay$scan$contexts),
              max(abs(unlist(active$state$theta)-unlist(replay$scan$state$theta)))<1e-7)
}
stopifnot(identical(before,rng()))
print(do.call(rbind,rows),digits=5)
cat("Deterministic order swap checks passed. RNG unchanged.\n")
