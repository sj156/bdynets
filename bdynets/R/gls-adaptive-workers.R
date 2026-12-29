# Chain count is statistical. Worker count is a resource limit independent
# of chain seeds, posterior draws and the checkpoint signature.
.agls_worker_count <- function(jobs, max_workers = NULL) {
  if (!is.null(max_workers))
    max_workers <- .agls_integer(max_workers, "max_workers", 1L)
  if (jobs <= 1L || identical(max_workers, 1L)) return(1L)
  physical <- parallel::detectCores(logical = FALSE)
  if (is.na(physical) || physical < 1L)
    physical <- if (is.null(max_workers)) 4L else max_workers
  limits <- suppressWarnings(as.integer(Sys.getenv(c("SLURM_CPUS_PER_TASK", "NSLOTS",
                                                    "PBS_NP", "LSB_DJOB_NUMPROC"))))
  if (is.null(max_workers)) max_workers <- .agls_integer(getOption("mc.cores", jobs), "mc.cores", 1L)
  check <- tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_"))
  as.integer(min(jobs, physical, max_workers, limits[!is.na(limits) & limits > 0L],
                 if (nzchar(check) && check != "false") 2L else jobs))
}

.agls_thread_vars <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                       "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS")

.agls_limit_threads <- function() {
  do.call(Sys.setenv, as.list(setNames(rep("1", length(.agls_thread_vars)), .agls_thread_vars)))
  # A forked BLAS may already have read its startup environment.
  if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
    RhpcBLASctl::blas_set_num_threads(1L)
    RhpcBLASctl::omp_set_num_threads(1L)
  }
  invisible(NULL)
}

.agls_local_cluster <- function(workers) {
  # Supply single-thread settings to socket workers *before* R starts,
  # then immediately restore the caller's environment, even on errors.
  old <- Sys.getenv(.agls_thread_vars, unset = NA_character_)
  on.exit({
    Sys.unsetenv(names(old)[is.na(old)])
    if (any(!is.na(old))) do.call(Sys.setenv, as.list(old[!is.na(old)]))
  })
  do.call(Sys.setenv, as.list(setNames(rep("1", length(old)), names(old))))
  parallel::makePSOCKcluster(workers, rscript_args = "--vanilla", useXDR = FALSE)
}

.agls_fork_job <- function(job, operation, shared, caller) {
  if (Sys.getpid() != caller) .agls_limit_threads()
  operation(job, shared)
}

.agls_map <- function(jobs, operation, shared, workers, socket = .Platform$OS.type == "windows") {
  if (workers == 1L) return(lapply(jobs, operation, shared))
  if (!socket) {
    # Force caller in the master, before forking. Existing fork workers
    # execute nested fits serially, with their own thread settings intact.
    caller <- Sys.getpid()
    return(parallel::mclapply(jobs, .agls_fork_job, operation = operation,
             shared = shared, caller = caller, mc.cores = workers, mc.set.seed = FALSE,
             mc.preschedule = TRUE, mc.allow.recursive = FALSE))
  }
  cluster <- .agls_local_cluster(workers)
  on.exit(try(parallel::stopCluster(cluster), silent = TRUE), add = TRUE)
  # Load the same installation before deserializing any package functions.
  initialize <- function(paths, path, rng) {
    .libPaths(paths)
    ns <- loadNamespace("bdynets")
    if (!identical(normalizePath(getNamespaceInfo(ns, "path")), path))
      stop("Worker loaded a different bdynets installation.")
    do.call(RNGkind, as.list(rng))
    NULL
  }
  environment(initialize) <- baseenv()
  path <- normalizePath(getNamespaceInfo(asNamespace("bdynets"), "path"))
  parallel::clusterCall(cluster, initialize, unique(c(dirname(path), .libPaths())), path, RNGkind())
  parallel::parLapply(cluster, jobs, operation, shared = shared)
}

.agls_train_job <- function(id, shared) {
  chain <- .agls_chain(shared$d, shared$cfg, id, shared$store)
  chain$worker_pid <- Sys.getpid()
  chain
}
