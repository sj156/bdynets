test_that("combined penalty and transport have consistent scale and gradients", {
  expect_error(gls_adaptive_control(projected_scale=NULL,level_discount=NULL,innovation_reference=.95),"innovation_reference")
  expect_error(gls_adaptive_control(matched="GLS",projected_scale=.3,innovation_reference=1),"innovation_reference")
  set.seed(135)
  X <- matrix(rnorm(36),6); L <- rnorm(6,sd=.03); B <- rnorm(6); H <- X%*%L
  beta <- rnorm(7); gp <- rep(.2,6);ce <- .25
  grid <- c(.9,.95,.98,.995)
  refs <- lapply(grid,.agls_dynamics,scale=.3,innovation_reference=.95)
  P <- function(H,d) .agls_ref_path(H,H,H,d)
  for(d in refs) {
    e <- 1e-6
    expect_equal(sum(.agls_dynamics_score(H,H,H,NULL,d,P(H,d))$H),
      (P(H+e,d)$penalty-P(H-e,d)$penalty)/(2*e),tolerance=1e-6)
    target <- function(b,l,w) {
      sum(dnorm(diff(b),sd=sqrt(w$W),log=TRUE))+dnorm(b[1],log=TRUE)+
      .agls_pair_density(.5*((B/gp)^2+(l/(ce*gp))^2))+P(X%*%l,w)$penalty
    }
    for(g in refs) {
      a <- .agls_grid_transport(B,L,beta,P(H,d),gp,ce,g$W,TRUE)
      r <- a$r
      expect_equal(P(H/r,g)$penalty,P(H,d)$penalty)
      expect_equal(a$log_ratio,target(beta*r,L/r,g)-target(beta,L,d)+(length(beta)-length(L))*log(r),tolerance=1e-9)
    }
  }
  W <- matrix(rep(sapply(refs,"[[","W"),each=6),6)
  tilt <- sapply(refs,function(d)P(H,d)$penalty)
  a <- .agls_collapsed_refresh(H,beta,beta[-1],H,.2,.3,diag(1),W)
  b <- .agls_collapsed_refresh(H,beta,beta[-1],H,.2,.3,diag(1),W,tilt)
  expect_equal(b$log_weights,a$log_weights+tilt)
})
