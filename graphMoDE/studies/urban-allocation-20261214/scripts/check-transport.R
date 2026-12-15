# Fixed inputs only. Run from the repository root with study path and DLL.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
study <- normalizePath(args[1])
source(file.path(study,"scripts/load-core.R"))
load_urban_core(study,args[2])
arms <- setNames(lapply(c("graph","mode"),function(m)
    jsonlite::read_json(file.path(study,"config",paste0("v3-",m,".json")),simplifyVector=TRUE)),
    c("graph","mode"))
seed <- function() get0(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
before <- seed()
close_enough <- function(x,y,tol=1e-8) {
    stopifnot(length(x)==length(y),all(is.finite(c(x,y))))
    err <- max(abs(x-y))
    if (err>tol) stop(sprintf("Difference %.12g exceeds tolerance %.12g",err,tol))
    err
}
select_slot <- function(a,b) {
    force(a);force(b)
    function(n,size,prob) {
        stopifnot(size==1L, a!=b, length(prob)==n, abs(sum(prob)-1)<1e-12)
        match(b,seq_len(n+1L)[-a])
    }
}


# Gaussian check. X0 ~ N(.3,1.2), X1|X0 ~ N(X0,.4), Y|X1 ~ N(X1,.7).
# The exact working conditional must give the marginal likelihood at every u.
B <- diag(1/sqrt(c(1.2,.4))) %*% rbind(c(1,0),c(-1,1))
sys <- list(B=B,prior_mean=c(.3,.3),log_root=sum(log(diag(B))))
y <- -.8
precision <- crossprod(B)+diag(c(0,1/.7))
R <- chol(precision)
map <- list(R=R,mu=solve(precision,crossprod(B)%*%sys$prior_mean+c(0,y/.7))[,1],
            log_det_L=-sum(log(diag(R))))
gauss <- vapply(list(c(-2,.1),c(0,0),c(.5,3)),function(u) {
    x <- .gmde_transport_decode(map,u,1L)
    w <- B %*% (as.numeric(x)-sys$prior_mean)
    C <- .gmde_transport_score(sys$log_root-.5*sum(w*w),map,u,dnorm(y,x[2],sqrt(.7),log=TRUE))
    close_enough(C[["C"]],dnorm(y,.3,sqrt(2.3),log=TRUE),1e-12)
},numeric(1))
cat("Gaussian marginal error",max(gauss),"\n")

# Tiny integer panel with different path dimensions, nonzero innovations
# and one site with all zero counts. Include singleton and empty cases.
K <- 4L
TT <- 6L
Y <- rbind(c(2,5,1,4,3,6),c(5,3,2,2,5,3),c(3,1,7,5,1,5),
           c(1,2,3,4,5,6),c(0,0,0,0,0,0),c(4,1,5,2,6,2))
history <- matrix((1:24*7L)%%9L,6L,K)
input <- list(Y=Y,history=history,ids=1:6)
panel <- cbind(history,Y)
d <- c(.801,.894,.949,.998)
pi0 <- (1:4)/10
field <- outer(1:6,1:4,function(i,k) sin(i*k/3))
paths <- lapply(seq_len(K),function(k)
    cbind(log(3)+.03*sin((0:TT)+k),outer(0:TT,seq_len(k),function(i,j) .02*cos(i+j))))
start <- function(z,theta,cfg) {
    s <- c(.gmde_sufficient(Y,z,K),list(Z=z,d=d,theta=theta,pi=pi0,field=field))
    .gmde_transport_start(input,s,.gmde_urban_candidate_contexts(input,z,cfg),engine)
}

# Expand the native blocks for testing only. Production-sized paths stay sparse.
as_reference_map <- function(map) {
    if (!is.null(map$R)) return(map)
    p <- dim(map$diagonal)[1L]
    map$R <- matrix(0,length(map$mu),length(map$mu))
    for (t in 0:TT) {
        rows <- t*p+seq_len(p)
        map$R[rows,rows] <- map$diagonal[,,t+1L]
        if (t<TT) map$R[rows,rows+p] <- map$super[,,t+1L]
    }
    map
}

# Independent dense reconstruction. Build the lag design directly, use
# individual Poisson masses, explicit initial density and transition factors.
# Check the Hessian and recover log|L| directly from a dense determinant.
reference <- function(scan,gate,cfg) {
    s <- scan$state
    log_prob <- gate-log(rowSums(exp(gate)))
    joint <- sum(log_prob[cbind(input$ids,s$Z)])
    logdet <- 0
    err <- c(score=0,Hessian=0,gradient=0,path=0,empty=0)
    for (k in 1:K) {
        g <- scan$groups[[k]]
        members <- which(s$Z==k)
        n <- length(members)
        total <- colSums(panel[members,,drop=FALSE])
        S <- colSums(Y[members,,drop=FALSE])
        level <- if (n) log1p(total/n) else numeric(ncol(panel))
        F <- cbind(1,sapply(1:k,function(j) level[K+1:TT-j]))
        p <- k+1L
        m0 <- c(log(mean(Y)),numeric(k))
        C0 <- diag(c(1,rep(.5,k)))
        guide <- gmde_discount_guide(S,n,F,diag(p),m0,C0,d[k],cfg$adjustment)
        W <- guide$innovation_covariance
        theta <- s$theta[[k]]
        stopifnot(s$N[k]==n,g$N==n,all(s$S[k,]==S),all(g$S==S),all(g$total==total),
                  all(scan$contexts[[k]]$F==F),all(g$F==F),identical(theta,g$theta),
                  identical(s$guides[[k]],g$guide),max(abs(g$guide$innovation_covariance-W))<1e-12)
        D <- (TT+1L)*p
        A <- matrix(0,TT,D)
        Q <- matrix(0,D,D)
        Q[1:p,1:p] <- solve(C0)
        for (t in 1:TT) {
            idx <- t*p+1:p
            A[t,idx] <- F[t,]
            both <- c(idx-p,idx)
            L <- cbind(-diag(p),diag(p))
            Q[both,both] <- Q[both,both]+crossprod(L,solve(W[,,t],L))
        }
        mu <- g$map$mu
        rate <- n*exp(drop(A%*%mu))
        Qr <- Q+crossprod(A,rate*A)
        grad <- crossprod(A,S-rate)-Q%*%(mu-rep(m0,TT+1L))
        err["gradient"] <- max(err["gradient"],sqrt(sum(grad*solve(Qr,grad))))
        working <- as_reference_map(g$map)
        err["Hessian"] <- max(err["Hessian"],abs(chol(Qr)-as.matrix(working$R)))
        x <- as.numeric(t(theta))
        eta <- drop(A%*%x)
        obs <- if (n) sum(dpois(Y[members,,drop=FALSE],rep(exp(eta),each=n),log=TRUE)) else 0
        lp <- sum(dnorm(theta[1,],m0,sqrt(diag(C0)),log=TRUE))+
            gmde_transition_log_density(theta,diag(p),W)-TT*p*log(2*pi)/2
        ld <- -.5*as.numeric(determinant(Qr,logarithm=TRUE)$modulus)
        r <- -D*log(2*pi)/2-ld-.5*drop(crossprod(x-mu,Qr%*%(x-mu)))
        raw <- obs+sum(lfactorial(Y[members,,drop=FALSE]))+lp-r
        err["score"] <- max(err["score"],abs(raw-g$score["C"]))
        err["path"] <- max(err["path"],abs(g$u-drop(chol(Qr)%*%(x-mu))),
                           abs(theta-.gmde_transport_decode(working,g$u,p)))
        if (!n) {
            stopifnot(g$score[["C"]]==0)
            err["empty"] <- max(err["empty"],abs(raw))
        }
        joint <- joint + obs + lp
        logdet <- logdet + ld
    }
    stopifnot(max(err)<2e-7)
    list(joint=joint,logdet=logdet,target=joint+logdet,error=err)
}
# Generate each starting point separately from a common set of standardized
# coordinates. The reverse step cannot reuse a forward proposal or its cache.
check_pairs <- function(cfg,gate,rest) {
    base_scan <- start(c(1L,rest),paths,cfg)
    u <- lapply(base_scan$groups,function(g) g$u)
    states <- lapply(1:K,function(a) {
        z <- c(a,rest)
        maps <- start(z,paths,cfg)$groups
        theta <- lapply(1:K,function(k)
            .gmde_transport_decode(as_reference_map(maps[[k]]$map),u[[k]],k+1L))
        start(z,theta,cfg)
    })
    refs <- lapply(states,reference,gate=gate,cfg=cfg)
    worst <- Reduce(pmax,lapply(refs,function(r) r$error))
    target <- vapply(refs,function(r) r$target,numeric(1))
    den <- vapply(1:K,function(a) log(sum(exp(target[-a]-max(target[-a]))))+max(target[-a]),numeric(1))
    flow <- matrix(0,K,K)
    estimates <- c(target=0,jacobian=0,q=0,inverse=0,balance=0)
    rejected <- 0L
    for (a in 1:K) for (b in (1:K)[-a]) {
        select <- function(n,size,prob) {
            close_enough(prob,exp(target[-a]-den[a]),1e-8)
            match(b,(1:K)[-a])
        }
        step <- .gmde_transport_site(states[[a]],1L,gate[1,],select,function(n)0)
        m <- step$move
        stopifnot(m$moved,m$proposal==b,identical(step$scan$state$Z,c(b,rest)))
        worst <- pmax(worst,reference(step$scan,gate,cfg)$error)
        estimates["target"] <- max(estimates["target"],
            abs(step$H-(target-target[a])),
            abs(m$log_joint_delta-(refs[[b]]$joint-refs[[a]]$joint)),
            abs(m$log_target_delta-m$log_joint_delta-m$log_J))
        estimates["jacobian"] <- max(estimates["jacobian"],
            abs(m$log_J-(refs[[b]]$logdet-refs[[a]]$logdet)))
        estimates["q"] <- max(estimates["q"],abs(m$log_q_forward-(target[b]-den[a])),
            abs(m$log_q_reverse-(target[a]-den[b])),abs(m$log_ratio-(den[a]-den[b])))
        flow[a,b] <- target[a]+m$log_q_forward+min(0,m$log_ratio)
        for (k in 1:K) {
            stopifnot(identical(step$scan$groups[[k]]$u,states[[a]]$groups[[k]]$u))
            if (!k %in% c(a,b)) stopifnot(identical(step$scan$groups[[k]],states[[a]]$groups[[k]]))
        }
        reverse <- start(step$scan$state$Z,step$scan$state$theta,cfg)
        back <- .gmde_transport_site(reverse,1L,gate[1,],select_slot(b,a),function(n)0)
        estimates["inverse"] <- max(estimates["inverse"],
            abs(unlist(back$scan$state$theta)-unlist(states[[a]]$state$theta)),
            abs(m$log_ratio+back$move$log_ratio),abs(step$H-step$H[b]-back$H))
        if (m$log_ratio < log(.999)) {
            no <- .gmde_transport_site(states[[a]],1L,gate[1,],select,function(n).999)
            stopifnot(!no$move$moved,identical(no$scan,states[[a]]))
            rejected <- rejected+1L
        }
    }
    estimates["balance"] <- max(abs(flow-t(flow)))
    stopifnot(max(estimates)<1e-7, rejected>0L)
    c(worst,estimates,pairs=K*(K-1L),rollbacks=rejected)
}

for (engine in c("sparse","block")) for (model in names(arms)) {
    cfg <- arms[[model]]$config
    cfg$K <- K
    gate <- if (model=="graph") field else matrix(log(pi0),nrow(Y),K,byrow=TRUE)
    cat(engine,model,"\n")
    print(rbind(empty=check_pairs(cfg,gate,c(1L,1L,2L,2L,1L)),
                full=check_pairs(cfg,gate,c(1L,2L,3L,4L,1L))),digits=5)
    # Fixed sequential scan with both zero-exposure and zero-count groups.
    initial <- start(c(3L,1L,1L,1L,2L,1L),paths,cfg)
    choose <- function(n,size,prob) which.max(prob)
    zero <- function(n) 0
    scan <- initial
    for (i in input$ids) {
        scan <- .gmde_transport_site(scan,i,gate[i,],choose,zero)$scan
        reference(scan,gate,cfg)
    }
    out <- .gmde_transport_allocation(input,initial$state,initial$contexts,model,choose,zero,engine)
    stopifnot(identical(scan$state,out$state),identical(scan$contexts,out$contexts),
              identical(out$state$d,d),identical(out$state$pi,pi0),identical(out$state$field,field))
    bad <- initial$contexts
    bad[[1L]]$config$first_lag <- 0L
    stopifnot(inherits(try(.gmde_transport_start(input,initial$state,bad,engine),silent=TRUE),"try-error"))
}
stopifnot(identical(before,seed()))
cat("Both gates, all directed pairs, sequential writes and rejected moves checked. No random draws.\n")
