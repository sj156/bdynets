test_that("path integral and innovation moments agree with a dense Gaussian", {
  set.seed(783)
  for(n in c(1, 5, 36)){
    W <- exp(rnorm(n)-2); D <- exp(rnorm(n)); u <- rnorm(n)
    s <- .agls_smooth_moments(D,u,W)
    E <- diag(n+1L)
    E[row(E)==col(E)+1L] <- -1
    J0 <- crossprod(E,E/c(1,W))
    J <- J0+diag(c(0,D))
    V <- solve(J)
    m <- c(V%*%c(0,u))
    expect_equal(s$mean,m,tolerance=1e-9)
    expect_equal(s$var,diag(V),tolerance=1e-9)
    expect_equal(s$step2,diff(m)^2+diag(E%*%V%*%t(E))[-1L],tolerance=1e-9)
    expect_equal(s$logdet,as.numeric(determinant(J)$modulus-determinant(J0)$modulus),tolerance=1e-9)
  }
})

flow_example <- function(b, common) {
  n <- 15; k <- 3
  y <- matrix(rpois(n*k,15),n)
  X <- matrix(rnorm(n*k),n)
  X[,1] <- X[,2]+.005*X[,1]
  Q <- matrix(sin(1:n),n)
  layout <- .agls_layout(.agls_dictionary(k,1L,NULL),k)
  B <- rnorm(k*k,sd=.05); L <- rnorm(k*k,sd=.04)
  beta <- cumsum(rnorm(n+1,sd=.4))
  gamma <- matrix(rnorm(k,sd=.2),1)
  alpha <- rnorm(k,mean=log(15),sd=.3)
  pool <- list(log_global=log(.25),calendar_variance=.36,mean=log(15),calendar_mean=.15)
  sd <- runif(k*k,.1,.4)
  off <- sweep(.agls_product(X,B,layout)+Q%*%gamma,2,alpha,"+")
  H <- .agls_product(X,L,layout)
  f <- matrix(rnorm(n*k),n)
  h <- rnorm(n)
  P <- solve(.25+.75*diag(k))
  list(y=y,X=X,Q=Q,layout=layout,sd=sd,ce=.25,pool=pool,beta=beta,
       B=B,L=L,alpha=alpha,gamma=gamma,off=off,H=H,ref=.agls_ref_path(y,H,off,.93),
       field=f*b+common*h-.5*(b^2+common^2),f=f,b=b,precision=P,discount=.93,
       eps=.125,nsteps=5L,h=h,common=common)
}

test_that("joint regression force, reversal and fitted intensity are consistent", {
  set.seed(5933)
  for(projected in c(FALSE,TRUE)) for(case in 1:5){
    b <- if(case==1)0 else .21
    common <- if(case %in% c(1,2,4))0 else .32
    a <- flow_example(b,common)
    if (projected) {
      a$discount <- .agls_dynamics(.93,.35)
      a$ref <- .agls_ref_path(a$y,a$H,a$off,a$discount)
    }
    a$collapse <- case>=4
    if(a$collapse)a$anchor <- list(i=c(1,8,15),z=c(-.1,.3,.1),prec=6)
    f <- do.call(.agls_flow,c(a,list(check=TRUE)))
    v <- rnorm(f$setup$d)
    q <- rnorm(length(v),sd=.08)
    step <- 1e-5
    grad <- sapply(seq_along(q),function(j){
      e <- as.numeric(seq_along(q)==j)*step
      (f$fun(q+e)$logp-f$fun(q-e)$logp)/(2*step)
    })
    expect_equal(grad,f$fun(q)$g,tolerance=1e-6)
    mv <- do.call(.agls_flow,c(a,list(momentum=v)))
    nms <- c("B","L","alpha","gamma","beta","off","H","ref","f","h")
    z <- a; z[nms] <- mv[nms]
    z$field <- b*z$f+common*z$h-.5*(b^2+common^2)
    expect_equal(mv$H,.agls_product(a$X,mv$L,a$layout),tolerance=1e-9)
    expect_equal(mv$off,sweep(.agls_product(a$X,mv$B,a$layout)+a$Q%*%mv$gamma,
                              2,mv$alpha,"+"),tolerance=1e-9)
    eta <- function(x) x$off+x$H*x$beta[-1L]+x$field
    if(a$collapse)expect_equal(eta(z),eta(a),tolerance=1e-9)
    back <- do.call(.agls_flow,c(z,list(momentum=mv$momentum)))
    for (nm in if(a$collapse)c("B","L","alpha","gamma","off","H") else nms)
      expect_equal(back[[nm]],a[[nm]],tolerance=1e-8)
    expect_equal(back$ratio,-mv$ratio,tolerance=1e-8)
    expect_equal(back$momentum,v,tolerance=1e-8)
  }
})

test_that("integrated pair prior and local scale draw agree with quadrature", {
  set.seed(907)
  for(a in c(.0001,.1,.5,2,50,1000,1001,1e5)){
    # y=sqrt(a)/lambda. Normalize in y coordinates.
    w <- function(y)exp(-y*y)*y*y/(a+y*y)
    m <- integrate(w,0,Inf,rel.tol=1e-10)$value
    lp <- log(2*m/sqrt(pi*a))
    expect_equal(.agls_pair_density(a),lp,tolerance=1e-8)
    draws <- .agls_local_refresh(rep(a,4000))
    h <- integrate(w,0,1)$value/m
    expect_lt(abs(mean(draws>=sqrt(a))-h),.04)
  }
})

test_that("joint dispersion move reverses with the same corrected field", {
  set.seed(9904)
  x <- flow_example(.25,.2)
  pool <- c(x$pool,list(prior_mean=.4,prior_precision=1/9,precision=matrix(16,3)))
  hist <- matrix(rnorm(length(x$y)),nrow(x$y))
  sig <- sqrt(.25^2+.2^2)
  for(prior in list(NULL,"graph","adaptive","light")){
    step <- c(.03,-.02,.012,-.01)
    m <- .agls_dispersion_jump(x$y,x$field,x$off,x$H,x$beta,x$ref,x$discount,
               pool,x$alpha,hist,.4,sig,33,prior,step)
    expected <- (x$field+sig^2/2)*(m$sigma/sig)-m$sigma^2/2
    b <- .agls_dispersion_jump(x$y,expected,m$off,x$H,x$beta,m$ref,x$discount,
               m$pool,m$alpha,hist,m$slope,m$sigma,33,prior,-step)
    expect_equal(b$off,x$off,tolerance=1e-9)
    expect_equal(b$alpha,x$alpha,tolerance=1e-9)
    expect_equal(b$sigma,sig,tolerance=1e-9)
    expect_equal(b$log_ratio,-m$log_ratio,tolerance=1e-8)
  }
})


test_that("local loading transport reverses and includes selection and Jacobian", {
  set.seed(1517)
  a <- flow_example(.2,.1)
  mov <- function(q,u,radial) .agls_load_jump(a$y,a$X,a$layout,a$field,
     q$B,q$L,q$beta,q$H,q$off,q$ref,a$discount,a$sd,a$ce,2L,u,radial)
  target <- function(q) {
    lp <- .agls_pair_density(.5*((q$B/a$sd)^2+(q$L/(a$ce*a$sd))^2))
    eta <- q$off+q$H*q$beta[-1L]+a$field
    sum(a$y*eta-exp(eta)) + lp + .agls_log_W(q$beta,q$ref$W) -
      q$beta[1]^2/2 + log(.agls_pick_weight(q$L)[2L])
  }
  for(radial in c(FALSE,TRUE))for(u in c(-1.3,.54)){
    b <- mov(a,u,radial)
    back <- mov(b,-u,radial)
    for(nm in c("B","L","beta","off","H","ref"))
      expect_equal(back[[nm]],a[[nm]],tolerance=1e-8)
    expect_equal(back$log_ratio,-b$log_ratio,tolerance=1e-8)
    log_jac <- (1+radial)*u+.5*sum(log(b$ref$W/a$ref$W))
    expect_equal(b$log_ratio,target(b)-target(a)+log_jac,tolerance=1e-8)
  }
})

test_that("affine orbit preserves training rates and recomputes the reference", {
  set.seed(28933)
  a <- flow_example(.18,.32)
  z <- .agls_affine(a$y,a$X,a$layout,a$B,a$L,a$beta,a$H,a$off,a$ref,a$discount,a$sd,a$ce)
  expect_equal(z$off+z$H*z$beta[-1],a$off+a$H*a$beta[-1],tolerance=1e-8)
  expect_equal(z$H,.agls_product(a$X,z$L,a$layout),tolerance=1e-8)
  expect_equal(z$ref,.agls_ref_path(a$y,z$H,z$off,a$discount),tolerance=1e-8)
  expect_true(all(is.finite(z$lambda) & z$lambda>0))
})
test_that("static and path transport has the intended metric and is reversible",{
  set.seed(9183)
  for(hist in c(FALSE,TRUE)){
    a <- flow_example(0,0)
    n <- nrow(a$y)
    z <- a[c("y","X","Q","layout","sd","pool","beta","B","alpha","gamma","off","H","field","eps","nsteps")]
    z$W <- rep(.06,n)
    z["history"] <- list(if(hist)matrix(rnorm(length(a$y)),n))
    z$slope <- .24
    if(hist)z$off <- z$off + z$history*z$slope
    info <- do.call(.agls_path_transport,c(z,list(check=TRUE)))
    D <- diag(n+1L); D[row(D)==col(D)+1L] <- -1
    J <- crossprod(D,D/c(1,z$W))+diag(c(0,info$J))
    expect_equal(J%*%info$K,rbind(0,info$S),tolerance=1e-9,ignore_attr=TRUE)
    q <- rnorm(ncol(info$K),sd=.1)
    grad <- vapply(seq_along(q),function(i){
      v <- as.numeric(i==seq_along(q))*1e-5
      (info$fun(q+v)$logp-info$fun(q-v)$logp)/2e-5
    },0.)
    expect_equal(grad,info$fun(q)$grad,tolerance=1e-6)
    v <- rnorm(length(q))
    mv <- do.call(.agls_path_transport,c(z,list(momentum=v)))
    r <- z; nm <- c("alpha","gamma","B","beta","slope","off")
    r[nm] <- mv[nm]
    expect_equal(r$off,sweep(.agls_product(r$X,r$B,r$layout)+r$Q%*%r$gamma,2,r$alpha,"+")+
                    (if(hist)r$history*r$slope else 0),tolerance=1e-9)
    back <- do.call(.agls_path_transport,c(r,list(momentum=mv$momentum)))
    for(j in nm)expect_equal(back[[j]],z[[j]],tolerance=1e-8)
    expect_equal(back$momentum,v,tolerance=1e-8)
    expect_equal(back$ratio,-mv$ratio,tolerance=1e-8)
  }
})

test_that("AR joint regression uses the dense stationary time precision and reverses",{
  set.seed(10312)
  steps <- rep(1L,15); steps[c(3,8,12)] <- c(2L,5L,17L)
  for(phi in c(-.56,.41)) for(common in c(0,.25)){
    d <- flow_example(.2,common)
    d$time_ar <- .agls_ar_time(phi,steps)
    d$discount <- .agls_dynamics(.95,.35,.95)
    d$ref <- .agls_ref_path(d$y,d$H,d$off,d$discount)
    Tinv <- solve(phi^abs(outer(cumsum(steps),cumsum(steps),"-")))
    a <- do.call(.agls_flow,c(d,list(check=TRUE)))
    q <- rnorm(a$setup$d,sd=.04)
    s <- a$fun(q)
    # The HMC map uses triangular field translations at fixed regression scales.
    dens <- function(x){
      eta <- x$off+x$H*d$beta[-1L]+d$b*x$f+common*x$h-.5*(d$b^2+common^2)
      sum(d$y*eta-exp(eta))-.5*sum(x$f*(Tinv%*%x$f%*%d$precision))-
        .5*sum(x$h*(Tinv%*%x$h))+.agls_log_ref(d$beta,x$ref)-
        sum(x$du*(a$setup$U+.5*x$du)*a$setup$inv)
    }
    expect_equal(dens(s)-dens(a$init),s$logp-a$init$logp,tolerance=1e-8)
    v <- rnorm(length(q))
    eps <- 1e-5
    expect_equal((a$fun(q+eps*v)$logp-a$fun(q-eps*v)$logp)/(2*eps),sum(s$g*v),tolerance=1e-6)
    p <- do.call(.agls_flow,c(d,list(momentum=v)))
    keys <- c("B","L","alpha","gamma","beta","off","H","ref","f","h")
    z <- d;z[keys] <- p[keys]
    z$field <- d$b*z$f+common*z$h-.5*(d$b^2+common^2)
    back <- do.call(.agls_flow,c(z,list(momentum=p$momentum)))
    expect_equal(back$momentum,v,tolerance=1e-8)
    expect_equal(back$ratio,-p$ratio,tolerance=1e-8)
  }
})
