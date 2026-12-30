test_that("lag contrasts stay within receivers and screen both signs", {
  X <- scale(cbind(1:12, 12:1, 1:12, rep(c(-1,1),6)))
  d <- data.frame(target=c(1,1,2,2,3,3,4), source=c(1,2,1,3,3,4,4))
  layout <- .agls_layout(.agls_dictionary(4L,NULL,d),4L)
  pairs <- .agls_contrasts(X,layout)
  expect_length(pairs,2)
  z <- do.call(rbind,pairs)
  expect_equal(z$i,c(1,3))
  expect_equal(z$j,c(2,4))
  expect_equal(z$sign,c(-1,1))
  expect_true(all(is.finite(z$weight) & z$weight>0))
  expect_length(.agls_contrasts(X*0,layout),0)
})

test_that("at duplicate lags the contrast follows its conditional Gaussian prior", {
  # The likelihood and W do not change for either sign. Check the actual
  # one-step innovation with unequal prior variances and a nonunit loading scale.
  ce <- .30
  s <- c(.32,.13,.4)
  B <- c(.55,-.22,.12)
  L <- c(.036,.07,-.06)
  beta <- seq(-.5,.5,length.out=13)
  y <- matrix(1,12,2)
  field <- matrix(seq(-.3,.2,length.out=24),12)
  d <- data.frame(target=c(1,1,2),source=c(1,2,1))
  layout <- .agls_layout(.agls_dictionary(2L,NULL,d),2L)
  for (sgn in c(-1,1)) {
    X <- scale(cbind(1:12,sgn*(1:12)))
    pairs <- .agls_contrasts(X,layout)
    H <- .agls_product(X,L,layout)
    off <- .agls_product(X,B,layout)
    ref <- .agls_ref_path(y,H,off,.95)
    seen <- logical()
    for (seed in 11:20) {
      set.seed(seed)
      v <- .agls_contrast_move(pairs,X,layout,y,field,off,H,B,L,beta,ref,.95,s,ce)
      set.seed(seed)
      sample.int(1L,1L,prob=1)
      static <- runif(1)<.5
      seen <- c(seen,static)
      A <- if (static) B else L/ce
      fixed <- A[1]+sgn*A[2]
      mean1 <- fixed*s[1]^2/sum(s[1:2]^2)
      sd1 <- prod(s[1:2])/sqrt(sum(s[1:2]^2))
      A[1] <- mean1+sqrt(1-.98^2)*(A[1]-mean1)+.98*sd1*rnorm(1)
      A[2] <- sgn*(fixed-A[1])
      expect_equal(v$B,if (static) A else B)
      expect_equal(v$L,if (static) L else ce*A)
    }
    expect_true(any(seen) && any(!seen))
  }
})

test_that("partial lag correlations preserve offsets, loadings and reference density", {
  set.seed(706)
  k <- 28L
  X <- matrix(rnorm(40*k),40L)
  X[,2] <- -X[,1]+.19*X[,2]
  X <- scale(X)
  d <- expand.grid(target=seq_len(k),source=1:2)
  layout <- .agls_layout(.agls_dictionary(k,NULL,d),k)
  pairs <- .agls_contrasts(X,layout)
  expect_length(pairs,k)
  B <- rnorm(2*k,sd=.1)
  L <- rnorm(2*k,sd=.05)
  beta <- sin(seq(0,4,length.out=41))
  s <- rep(c(.11,.28),k)
  y <- matrix(rpois(40*k,1.5),40)
  baseline <- matrix(rnorm(40*k,sd=.2),40)
  field <- matrix(rnorm(40*k,sd=.25),40)
  off <- baseline+.agls_product(X,B,layout)
  H <- .agls_product(X,L,layout)
  ref <- .agls_ref_path(y,H,off,.90)
  seen <- logical()
  for(i in 1:12) {
    v <- .agls_contrast_move(pairs,X,layout,y,field,off,H,B,L,beta,ref,.90,s,.25)
    ne <- function(a)a[seq(1,2*k,2)]-a[seq(2,2*k,2)]
    expect_equal(ne(v$B),ne(B))
    expect_equal(ne(v$L),ne(L))
    changed <- colSums(matrix((v$B!=B)|(v$L!=L),2))>0
    if (any(changed)) seen <- c(seen,v$static)
    expect_lte(sum(changed),24)
    expect_equal(sum(changed),24*v$acc)
    expect_equal(v$off,baseline+.agls_product(X,v$B,layout))
    expect_equal(v$H,.agls_product(X,v$L,layout))
    fresh <- .agls_ref_path(y,v$H,v$off,.90)
    expect_equal(v$ref,fresh)
    expect_equal(v$lp,.agls_log_W(beta,fresh$W))
  }
  expect_true(any(seen) && any(!seen))
})
