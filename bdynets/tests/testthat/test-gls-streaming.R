test_that("streaming screens check every chunk, including ties and short chunks", {
  store <- .gls_prepare_draw_store(tempfile(), 2L)
  on.exit(unlink(dirname(store$path), recursive = TRUE))
  a <- cbind(c(0, .01, .02, .03, .04), c(.01, .01, 0, 0, .02))
  buffer <- .gls_draw_buffer(store, 1L, nrow(a))
  for (i in c(1L, 3L, 5L)) {
    end <- min(i + 1L, nrow(a))
    buffer <- .gls_write_draw_chunk(buffer, list(amplitude = a[i:end, , drop = FALSE]),
                                    end - i + 1L, 2L + 2L * end)
  }
  fit <- structure(list(draw_store = store, pairs = data.frame(pair_id = 1:2),
    chains = list(list(chain_id = 1L, draw_chunks = .gls_draw_chunks(buffer))),
    control = list(n_iter = 12L, burn_mcmc = 2L, thin = 2L)), class = "gls_adaptive_fit")
  actual <- gls_screen(fit, .01, .6)
  expect_gls_screens_equal(actual, gls_screen(a, .01, .6))
  expect_identical(actual$selected, c(FALSE, FALSE))
  expect_identical(gls_screen(fit, .01, .59)$selected, c(TRUE, FALSE))
  last <- file.path(store$path, buffer$files[3L])
  chunk <- readRDS(last)
  chunk$iteration <- 13L
  saveRDS(chunk, last)
  expect_error(gls_screen(fit), "Checksum")
  fit$chains[[1L]]$draw_chunks$hashes[3L] <- unname(tools::md5sum(last))
  expect_error(gls_screen(fit), "Unexpected draw range")
  chunk$iteration <- 12L
  chunk$draws$amplitude[1L, 2L] <- -1
  saveRDS(chunk, last)
  fit$chains[[1L]]$draw_chunks$hashes[3L] <- unname(tools::md5sum(last))
  expect_error(gls_screen(fit), "nonnegative")
})

test_that("general trace batches respect scheduler caps and reproduce all diagnostics", {
  dir <- tempfile()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  old <- Sys.getenv("SLURM_CPUS_PER_TASK", unset = NA_character_)
  on.exit(if (is.na(old)) Sys.unsetenv("SLURM_CPUS_PER_TASK")
          else Sys.setenv(SLURM_CPUS_PER_TASK = old), add = TRUE)
  Sys.setenv(SLURM_CPUS_PER_TASK = "1")
  threads <- Sys.getenv(.agls_thread_vars, unset = NA_character_)
  set.seed(411)
  graph <- gls_grid(2L)
  Y <- matrix(1 + rpois(16L * nrow(graph$edges), 4), 16L)
  cfg <- gls_control("smoke", n_iter = 13L, burn_mcmc = 2L, thin = 2L,
    n_chains = 2L, parallel_chains = TRUE, state_block_substeps = 1L,
    shrinkage_substeps = 1L, scale_move_steps = 1L,
    startup_min_static_acceptance = 0, startup_min_static_accepts = 0L)
  fit <- gls_fit_general(Y, graph, cbind(sin(1:16), cos(1:16)), control = cfg,
                         draw_dir = dir, chunk_size = 2L, max_workers = 2L)
  expect_identical(vapply(fit$chains, "[[", integer(1), "worker_pid"), rep(Sys.getpid(), 2L))
  expect_identical(Sys.getenv(.agls_thread_vars, unset = NA_character_), threads)
  full <- gls_load_draws(fit)
  # Force 3 adjacent traces per batch, a partial final batch and odd chain lengths.
  small <- .gls_general_statistics(fit, cfg, screen = TRUE, pair_bytes = 8 * 10 * 3)
  expect_identical(small$diagnostics, basic_convergence(full, full$signal, cfg))
  expect_identical(small$screen, gls_screen(fit))
  expect_gls_screens_equal(small$screen, gls_screen(full))
  expect_identical(summary.gls_general_fit(fit), summary.gls_general_fit(full))
  bad <- file.path(fit$draw_store$path, fit$chains[[2L]]$draw_chunks$files[3L])
  writeBin(as.raw(0), bad)
  expect_error(.gls_general_statistics(fit, cfg, pair_bytes = 1), "Checksum")
})

test_that("matched checkpoint codec is recorded and respected across restarts", {
  parent <- tempfile()
  dir.create(parent)
  on.exit(unlink(parent, recursive = TRUE), add = TRUE)
  old <- options(bdynets.gls.draw_codec = "auto")
  on.exit(options(old), add = TRUE)
  inputs <- list(control = list(matched = "GLS", work_prior = "adaptive"))
  path <- .gls_checkpoint_directory(file.path(parent, "auto"), 2L)
  store <- .gls_checkpoint_store(path, NULL, 2L, 2L, FALSE, inputs)
  expect_identical(store$codec, if (.gls_has_zstd()) "zstd" else "gzip")
  expect_identical(readRDS(file.path(path, "run.rds"))$store$codec, store$codec)
  buffer <- .gls_draw_buffer(store, 1L, 2L)
  draws <- list(amplitude = matrix(c(.1, .2), 2, 1))
  buffer <- .gls_write_draw_chunk(buffer, draws, 2L, 2L)
  file <- file.path(store$path, buffer$files[1L])
  expect_identical(readRDS(file)$draws, draws)
  magic <- if (store$codec == "zstd") c(0x28, 0xb5, 0x2f, 0xfd) else c(0x1f, 0x8b)
  expect_identical(readBin(file, "raw", length(magic)), as.raw(magic))
  options(bdynets.gls.draw_codec = "gzip")
  expect_identical(.gls_checkpoint_store(path, NULL, 2L, 2L, TRUE, inputs), store)
  portable <- .gls_checkpoint_directory(file.path(parent, "portable"), 2L)
  expect_identical(.gls_checkpoint_store(portable, NULL, 2L, 2L, FALSE, inputs)$codec, "gzip")
  expect_identical(.gls_draw_codec(list(version = 1L)), "gzip")
  expect_error(.gls_draw_codec(list(codec = "invalid")), "Unknown")
})

test_that("historical applications retain their locally bound chain implementation", {
  e <- new.env(parent = environment(fit_general_gls))
  e$fit_general_chain <- function(Y, X, Q, pairs, means, chain_id, ...) {
    list(chain_id = chain_id, custom = TRUE)
  }
  engine <- fit_general_gls
  sockets <- fit_general_chains_psock
  environment(engine) <- environment(sockets) <- e
  cfg <- list(n_chains = 2L, parallel_chains = FALSE)
  result <- engine(NULL, NULL, NULL, NULL, NULL, 0, cfg, draw_store = list())
  expect_true(all(vapply(result$chains, function(z) z$custom, TRUE)))
  result <- sockets(1:2, 1L, NULL, NULL, NULL, NULL, NULL, 0, cfg, list(), NULL)
  expect_true(all(vapply(result, function(z) z$custom, TRUE)))
})
