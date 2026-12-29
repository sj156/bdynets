test_that("expanded intercept moves preserve standardized deviations and offsets", {
  y <- matrix(rep(1:3, each = 8), 8L, 3L)
  pool <- .agls_initial_pool(y, 2L)
  a <- pool$mean + c(-.1, 0, .2)
  hist <- matrix(seq(-.4, .4, length.out = length(y)), nrow(y))
  eta <- sweep(.6 * hist, 2L, a, "+")
  set.seed(540)
  for (i in 1:25) {
    m <- .agls_intercept_move(pool, a, hist, .6, y, eta)
    if (!is.null(m)) break
  }
  expect_false(is.null(m))
  expect_equal((m$alpha - m$pool$mean) / exp(m$pool$log_global),
               (a - pool$mean) / exp(pool$log_global))
  expect_equal(eta + m$delta, sweep(m$slope * hist, 2L, m$alpha, "+"))
  expect_equal(as.vector(m$pool$precision), rep(exp(-2 * m$pool$log_global), 3L))
})

test_that("expanded regression packs a complete prior block for each receiver", {
  layout <- .agls_layout(.agls_dictionary(3L, NULL, data.frame(
    target = c(1,2,2,2,3,3), source = c(1,2,1,3,2,3), lag = c(1,1,3,3,1,3))), 3L)
  at <- .agls_joint_layout(layout, 2L)
  expect_equal(at$base, c(1:3, 6:8, 15:17))
  expect_equal(at$terms, c(4:5, 9:14, 18:21))
  expect_equal(sort(c(at$base, at$terms)), 1:21)
})

test_that("single-group dictionaries have defined active scales and no graph gradient", {
  set.seed(9707)
  Y <- matrix(rpois(42, 4), 14L, 3L)
  G <- gls_graph(data.frame(name = letters[1:3]), matrix(0, 3L, 3L))
  for (own in c(TRUE, FALSE)) {
    P <- data.frame(target = 1:3, source = if (own) 1:3 else c(2,3,1))
    f <- gls_fit_adaptive(Y, G, train_rows = 2:11, pairs = P,
                           control = gls_adaptive_control(n_iter = 10, n_chains = 1))
    expect_true(f$control$expanded)
    expect_equal(nrow(gls_screen(f)), 3)
    expect_true(all(is.finite(predict(f)$mean)))
    labels <- gls_diagnostics(f)$parameter
    expect_false("chi" %in% labels)
    expect_identical("tau_own" %in% labels, own)
    expect_identical("tau" %in% labels, !own)
  }
  expect_error(gls_adaptive_control(expanded = 2), "expanded")
})
