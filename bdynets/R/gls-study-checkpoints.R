# Study kernels use the package's immutable run manifest and draw-chunk index.
# Rebuild fixed designs from inputs. Only carry mutable chain state across runs.
.gls_study_restart <- function(store, chain_id, frame) {
  if (is.null(store$checkpoint_dir)) return(list(iteration = 0L, elapsed = 0))
  path <- file.path(store$checkpoint_dir, sprintf("chain-%04d", chain_id))
  dir.create(path, showWarnings = FALSE)
  lock <- .gls_checkpoint_lock(file.path(path, "chain.lock"))
  tryCatch({
    old <- .gls_restore_chain(path, store, chain_id)
    if (!is.null(old) && is.null(old$result)) {
      list2env(old$state, envir = frame)
      frame$buffer[names(old$index)] <- old$index
      assign(".Random.seed", old$rng, envir = .GlobalEnv)
    }
    list(path = path, lock = lock, result = old$result,
         iteration = if (is.null(old)) 0L else old$iteration,
         elapsed = if (is.null(old)) 0 else old$elapsed)
  }, error = function(e) {
    filelock::unlock(lock)
    stop(e)
  })
}

.gls_study_checkpoint <- function(resume, iteration, names, frame, result = NULL) {
  if (is.null(resume$path)) return(invisible(NULL))
  state <- if (is.null(result)) mget(names, envir = frame, inherits = FALSE)
  record <- list(iteration = iteration, chain_id = frame$chain_id,
    index = .gls_draw_chunks(frame$buffer), state = state, result = result,
    rng = get(".Random.seed", envir = .GlobalEnv),
    elapsed = resume$elapsed + as.numeric(difftime(Sys.time(), frame$start, units = "secs")))
  .gls_commit_chain(record, resume$path)
  # A guard can interrupt only after the new state and all its draws are durable.
  store <- frame$draw_store
  if (is.function(store$checkpoint_guard))
    store$checkpoint_guard(store$path, store$min_free_gib)
}

# Caller owns the job lock. Only retire exact, verified draw chunks created
# by this run, never a directory tree. Keep the four small final snapshots
# and run manifest as provenance. A partial retirement can be retried.
.gls_study_retire_chunks <- function(directory, result_path, result_hash, indices, dry_run = FALSE) {
  if (!identical(digest::digest(file = result_path, algo = "sha256"), result_hash))
    stop("Cannot verify the compact result.")
  manifest <- readRDS(file.path(directory, "run.rds"))
  path <- manifest$store$path
  if (.Platform$OS.type == "windows") path <- chartr("\\", "/", path)
  if (!identical(dirname(normalizePath(path, winslash = "/")), normalizePath(directory, winslash = "/")))
    stop("Draw store outside this run.")
  receipt <- file.path(directory, "retired.rds")
  identity <- list(result = result_hash, index = digest::digest(indices, algo = "sha256"))
  if (file.exists(receipt)) {
    if (!identical(readRDS(receipt)$identity, identity)) stop("Retirement identity mismatch.")
    return(invisible(NULL))
  }
  files <- character()
  locks <- list()
  on.exit(lapply(locks, filelock::unlock), add = TRUE)
  for (id in seq_along(indices)) {
    name <- sprintf("chain-%04d", id)
    folder <- file.path(directory, name)
    lock <- .gls_checkpoint_lock(file.path(folder, "chain.lock"))
    # Keep every lock until all four chains have been checked.
    locks[[id]] <- lock
    state <- readRDS(tail(.gls_chain_snapshots(folder), 1L))
    index <- indices[[id]]
    expected <- file.path(name, sprintf("chunk-%08d.rds", seq_along(index$files)))
    if (is.null(state$result) || !identical(state$index, index) ||
        !identical(index$files, expected) || !length(expected) ||
        !identical(normalizePath(file.path(path, name), winslash = "/"), file.path(path, name)))
      stop("Incomplete or mismatched chain ", id)
    chunks <- file.path(path, expected)
    keep <- file.exists(chunks)
    if (any(keep) && !identical(unname(tools::md5sum(chunks[keep])), index$hashes[keep]))
      stop("Draw checksum mismatch for chain ", id)
    files <- c(files, chunks[keep])
  }
  if (dry_run) return(files)
  if (length(files) && unlink(files, expand = FALSE) != 0L) stop("Could not retire verified chunks.")
  .gls_checkpoint_publish(list(identity = identity, files = lapply(indices, `[[`, "files"),
                              finished = Sys.time()), receipt)
  invisible(NULL)
}
