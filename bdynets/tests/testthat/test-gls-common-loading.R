test_that("the common loading penalty acts only on the shared direction", {
  s <- .3
  w <- 1.7
  plain <- .agls_dynamics(.8, s)
  tilted <- .agls_dynamics(.8, s, common_loading_penalty=w)
  expect_identical(plain, list(W=(1-.8)/.8, scale=s))
  expect_identical(.agls_dynamics(.8, s, common_loading_penalty=0), plain)
  expect_identical(.agls_dynamics(.8, NULL), .8)
  extra <- function(H) {
    p <- function(d) .agls_ref_path(H, H, H, d)$penalty
    p(tilted) - p(plain)
  }
  x <- c(-.2, .1, .3)
  contrast <- cbind(x, -x, x/2, -x/2)
  expect_equal(extra(contrast), 0)
  expect_equal(extra(contrast + x), extra(0*contrast + x))
  expect_equal(extra(-contrast - x), extra(contrast + x))
  for (k in c(1L, 3L, 9L)) {
    H <- matrix(x, length(x), k)
    expect_equal(extra(H), -.5*w*k^2*sum((x/s)^4))
    expect_equal(extra(H/sqrt(k)), -.5*w*sum((x/s)^4))
  }
})

test_that("the projected score differentiates the full loading penalty", {
  H <- matrix(c(-.1, .05, .08, .12, .2, .07, -.15, -.04, .2, .15, .08, .05), 4L)
  for (anchor in list(NULL, .95)) {
    d <- .agls_dynamics(.88, .32, anchor, common_loading_penalty=1.3)
    ref <- function(h) .agls_ref_path(H, h, H, d)
    score <- .agls_dynamics_score(H, H, H, NULL, d, ref(H))
    eps <- 1e-6
    numeric_score <- vapply(seq_along(H), function(i) {
      step <- 0*H
      step[i] <- eps
      (ref(H+step)$penalty - ref(H-step)$penalty)/(2*eps)
    }, 0.)
    expect_equal(score$off, 0)
    expect_equal(score$H, matrix(numeric_score, nrow(H)), tolerance=1e-7)
  }
})

test_that("moving a single loading includes the common penalty across all nodes", {
  k <- 3L
  layout <- .agls_layout(.agls_dictionary(k, 1L, NULL), k)
  X <- matrix(sin(1:15), ncol=k)
  y <- matrix(1, nrow(X), k)
  B <- seq(.02, .1, length.out=layout$m)
  L <- rev(B)
  H <- .agls_product(X, L, layout)
  off <- .agls_product(X, B, layout)
  move <- function(w) {
    d <- .agls_dynamics(.9, .25, common_loading_penalty=w)
    ref <- .agls_ref_path(y, H, off, d)
    .agls_load_jump(y, X, layout, 0*y, B, L, seq(0, .5, by=.1), H, off, ref,
                    d, rep(.2, layout$m), .25, 2L, .5)
  }
  a <- move(0)
  b <- move(2)
  extra <- function(h) -sum((rowSums(h)/(sqrt(k)*.25))^4)
  expect_identical(a$H, b$H)
  expect_equal(b$log_ratio - a$log_ratio, extra(b$H) - extra(H))
})

test_that("grid transport preserves the innovation-scaled common projection", {
  B <- c(.1, -.2, .3)
  L <- c(.08, -.04, .12)
  beta <- seq(0, .8, by=.2) - .3
  X <- matrix(cos(1:12), 4L)
  H <- sweep(X, 2L, L, "*")
  base <- c(.2, .3, .4)
  ce <- .25
  target <- function(l, b, ref) {
    sum(dnorm(diff(b), sd=sqrt(ref$W), log=TRUE)) + dnorm(b[1], log=TRUE) +
      .agls_pair_density(.5*((B/base)^2+(l/(ce*base))^2)) + ref$penalty
  }
  for (anchor in list(NULL, .95)) {
    combined <- !is.null(anchor)
    d <- .agls_dynamics(.89, .25, anchor, common_loading_penalty=2)
    g <- .agls_dynamics(.96, .25, anchor, common_loading_penalty=2)
    ref <- .agls_ref_path(H, H, H, d)
    a <- .agls_grid_transport(B, L, beta, ref, base, ce, g$W, combined)
    r <- a$r
    next_ref <- .agls_ref_path(H, H/r, H, g)
    fixed <- .agls_ref_path(H, H, H, g)
    expect_equal(fixed$penalty, ref$penalty * if (combined) r^4 else 1)
    expect_equal(next_ref$penalty, ref$penalty * if (combined) 1 else r^(-4))
    back <- .agls_grid_transport(B, L/r, beta*r, next_ref, base, ce, d$W, combined)
    expect_equal(a$log_ratio, -back$log_ratio)
    expect_equal(a$log_ratio, target(L/r, beta*r, next_ref) - target(L, beta, ref) +
                   (length(beta)-length(L))*log(r))
  }
})

test_that("quartic grid penalties match direct sums at every scale", {
  H <- matrix(sin(seq_len(48))*.05, 12L)
  for (weight in c(0, 1, 1.7)) {
    ds <- lapply((40:99)/100, .agls_dynamics, scale=.35,
                 innovation_reference=.95, common_loading_penalty=weight)
    refs <- lapply(ds, function(d) .agls_ref_path(H, H, H, d))
    scales <- vapply(ds, "[[", 0., "scale")
    target <- vapply(refs, "[[", 0., "penalty")
    for (j in c(1, 27, 60)) {
      expect_equal(.agls_grid_penalties(refs[[j]], scales, j), target, tolerance=1e-12)
    }
  }
})

test_that("batched RE log weights match separate smoothing for nonconstant paths", {
  set.seed(714)
  for (n in c(1L, 20L, 120L)) {
    W <- cbind(.01, .2, matrix(runif(3*n, .001, 1), n))
    beta <- c(20, cumsum(rnorm(n)))
    z <- beta[-1L]
    dz <- c(z[1L], diff(z))
    for (mult in c(0, 1, 1e8)) {
      J <- rexp(n)*mult
      u <- rnorm(n)*sqrt(J)
      separate <- apply(W, 2L, function(w) {
        V <- w
        V[1L] <- V[1L]+1
        r <- dz/V
        fit <- .agls_smooth_moments(J, u-r+c(r[-1L], 0), w)
        delta <- fit$mean[-1L]
        d <- dz + c(delta[1L], diff(delta))
        -.5*(sum(d^2/V)+sum(delta*(J*delta-2*u))+fit$logdet)
      })
      expect_equal(.agls_collapsed_weights(J,u,beta,W), unname(separate), tolerance=1e-11)
    }
  }
  expect_error(.agls_collapsed_weights(1,1,1,matrix(1)), "dimensions")
  expect_error(.agls_collapsed_weights(1,1,c(0,1),matrix(0)), "precision")
})
