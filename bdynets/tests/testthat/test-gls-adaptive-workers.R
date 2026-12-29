test_that("adaptive GLS assigns independent chains to a bounded worker pool", {
  set.seed(12)
  Y <- matrix(rpois(4L * 20L, 4), 20, 4)
  graph <- gls_graph(data.frame(name = letters[1:4]), matrix(0, 4, 4))
  cfg <- gls_adaptive_control(n_iter = 12L, burn_mcmc = 4L, thin = 2L,
                              likelihood = "nb", seed = 17L)
  expect_identical(cfg$n_chains, 4L)
  fit <- function(...) gls_fit_adaptive(Y, graph, cbind(sin(1:20), cos(1:20)),
                                         train_rows = 2:15, control = cfg, ...)
  pids <- function(x) unique(vapply(x$chains, "[[", integer(1), "worker_pid"))
  expect_error(fit(max_workers = 0), "max_workers")
  serial <- fit(max_workers = 1L)
  expect_identical(pids(serial), Sys.getpid())
  threads <- Sys.getenv(.agls_thread_vars, unset = NA_character_)
  automatic <- fit()
  expect_identical(Sys.getenv(.agls_thread_vars, unset = NA_character_), threads)
  expect_equal(automatic$max_workers, .agls_worker_count(4L))
  expect_length(pids(automatic), automatic$max_workers)
  path <- tempfile()
  disk <- fit(max_workers = 2L, checkpoint_dir = path, checkpoint_every = 3L)
  expect_length(pids(disk), .agls_worker_count(4L, 2L))
  loaded <- gls_load_draws(fit(max_workers = 1L, checkpoint_dir = path,
                               checkpoint_every = 3L, resume = TRUE))
  for (field in c("seed", "b", "ell", "beta", "amps", "last", "pars", "calendar")) {
    reference <- lapply(serial$chains, "[[", field)
    expect_identical(lapply(automatic$chains, "[[", field), reference)
    expect_identical(lapply(loaded$chains, "[[", field), reference)
  }
  expect_error(predict(automatic, max_workers = -1L), "max_workers")
  # Unequal numbers of draws across three chains, skipping chain two.
  ids <- c(1L, 3L, 9L, 13L, 14L, 16L)
  reference <- predict(serial, draws = ids)
  expect_identical(predict(automatic, draws = ids), reference)
  expect_identical(predict(disk, draws = ids), reference)
  expect_identical(predict(disk, draws = ids, max_workers = 1L), reference)
  individual <- lapply(ids, function(id) predict(serial, draws = id)$mean)
  expect_equal(reference$mean, Reduce(`+`, individual) / length(ids))
  expect_identical(predict(automatic, draws = 9L), predict(serial, draws = 9L))
})
