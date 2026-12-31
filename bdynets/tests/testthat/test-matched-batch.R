test_that("wide independent-time EP agrees with the small-panel update", {
  # Add sites with zero loading and zero cross-correlation. They carry no
  # information on beta. The original 31 sites take the scalar code path.
  run <- function(k, size, sigma) {
    i <- seq_len(4L*k)
    H <- matrix(ifelse(i<=124L, sin(i)*.08, 0), 4L)
    Y <- matrix(i%%12L, 4L)
    K <- diag(k)
    K[1:31,1:31] <- .4^abs(outer(1:31,1:31,"-"))
    set.seed(27)
    .agls_filterMatchedImpl(log(Y+1), Y, K, matrix(0,4L,k), numeric(4), H, 0,
                            rep(.04,4), numeric(4), sigma, 0, size)
  }
  for(size in c(Inf, 2.5)) for(s in c(.15, 1e-8)) {
    small <- run(31L,size,s)
    for(k in c(32L,35L,64L)) {
      wide <- run(k,size,s)
      expect_equal(wide$prior_m, small$prior_m, tolerance=1e-9)
      expect_equal(wide$prior_v, small$prior_v, tolerance=1e-9)
      expect_equal(wide$mean[,1:31], small$mean, tolerance=1e-9)
    }
  }
})
