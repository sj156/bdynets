test_that("PG scale transport matches the integrated likelihood and maps Gaussian conditionals", {
  set.seed(231045)
  for (dim in list(c(12L, 4L), c(5L, 9L))) {
    n <- dim[1L]; p <- dim[2L]
    X <- matrix(rnorm(n*p), n, p)
    X[, p] <- X[, 1L]
    w <- runif(n, .4, 2)
    y <- rnorm(n)
    b <- rnorm(p)
    sd <- runif(p, .2, .7)
    r <- 1.9
    block <- function(b, sd) bdynets:::.gls_global_transport_block(X, y, w, b, sd)
    move <- function(b) bdynets:::.gls_transport_coefficient(block(b, sd), r)
    actual <- move(b)
    reverse <- bdynets:::.gls_transport_coefficient(block(actual, r*sd), 1/r)
    expect_equal(reverse, b, tolerance = 1e-10)

    gaussian <- function(sd) {
      V <- solve(crossprod(X, X*w) + diag(1/sd^2))
      list(V = V, m = as.numeric(V %*% crossprod(X, w*y)))
    }
    a <- gaussian(sd); z <- gaussian(sd*r)
    J <- sapply(seq_len(p), function(i) move(b + diag(p)[,i]) - actual)
    expect_equal(unname(J %*% a$V %*% t(J)), unname(z$V), tolerance = 1e-10)
    expect_equal(move(a$m), z$m, tolerance = 1e-10)

    b1 <- block(b, sd)
    marginal <- function(scale) {
      s <- (scale * b1$d)^2
      -sum(log1p(s) + b1$response^2/(1+s))/2
    }
    direct <- function(scale) {
      V <- diag(1/w) + tcrossprod(sweep(X, 2, sd*scale, "*"))
      -as.numeric(determinant(V, logarithm = TRUE)$modulus)/2 -
        as.numeric(crossprod(y, solve(V, y)))/2
    }
    expect_equal(marginal(r) - marginal(1), direct(r) - direct(1), tolerance = 1e-10)
  }
})

test_that("global transport preserves cache coherence in irregular target dictionaries", {
  set.seed(23022)
  nt <- 9L; k <- 3L
  Y <- matrix(rpois(nt*k, 3), nt, k)
  X <- matrix(rnorm(nt*k), nt, k)
  pairs <- data.frame(source = c(1L,2L,1L,2L,3L,1L), target = c(1L,1L,2L,2L,2L,3L))
  ids <- split(seq_len(nrow(pairs)), pairs$target)
  baseline <- matrix(rnorm(nt*k), nt, k)
  omega <- matrix(runif(nt*k, .3, 1.8), nt, k)
  ystar <- matrix(rnorm(nt*k), nt, k)
  beta <- matrix(rnorm(nt), ncol = 1)
  attr(beta, "initial") <- -.3
  for (static in c(FALSE, TRUE)) {
    cfg <- gls_control(global_scale_transport = TRUE, static_network = static)
    B <- if (static) rnorm(nrow(pairs), sd=.1) else numeric(nrow(pairs))
    L <- matrix(rnorm(nrow(pairs), sd=.07), ncol=1L)
    H <- bdynets:::build_network_array(X, pairs, L, 1L, k)
    offset <- baseline + bdynets:::static_network(X, pairs, B)
    ref <- bdynets:::reference_path(Y, H, offset, .95, cfg)
    changed <- FALSE
    for (i in 1:12) {
      z <- bdynets:::.gls_transport_global_scale(Y, X, pairs, ids, baseline, ystar, omega,
        B, L, H, offset, beta, .95, ref, .1, seq_along(B), rep(.9,length(B)), 1, cfg)
      expect_equal(z$H, bdynets:::build_network_array(X,pairs,z$L,1L,k), tolerance=1e-12)
      expect_equal(z$offset, baseline + bdynets:::static_network(X,pairs,z$B), tolerance=1e-12)
      expect_equal(z$ref, bdynets:::reference_path(Y,z$H,z$offset,.95,cfg), tolerance=1e-10)
      if (!static) expect_identical(z$B, B)
      changed <- changed || z$accepted == 1L
    }
    expect_true(changed)
  }
})
