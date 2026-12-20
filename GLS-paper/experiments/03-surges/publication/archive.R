# The original Linux split archive is authoritative. Reuse its panel validator
# and the same identity builder the scheduler uses for the two adaptive fits.
s3_hash <- function(x) digest::digest(x, algo = "sha256")
s3_windows <- c("first", "early", "quiet")

s3_open <- function(paper, bundle) {
  if (!identical(readLines(file.path(bundle, "specification.txt")),
                 "adaptive-hierarchical-calendar-v3"))
    stop("Expected the original hierarchical Linux input bundle.")
  src <- file.path(paper, "experiments")
  engine <- new.env()
  for (f in c("study.R", "designs.R", "methods.R", "external.R", "workflow.R",
              "03-surges/comparison-archive.R"))
    source(file.path(src, f), local = engine)
  archive <- engine$surge_comparison_archive(paste0("--results-dir=", bundle))
  if (is.null(archive)) stop("Missing study3/study3-comparison.dcf in the original inputs.")
  data <- file.path(archive$root, "panels", "03-surges")
  root <- file.path(archive$root, "adaptive", "03-surges")
  panels <- read.csv(file.path(data, "panels.csv"))
  # Confirm the scoring denominators against the frozen target-by-time masks.
  counts <- t(vapply(panels$path, function(rel) {
    p <- readRDS(file.path(data, rel))
    vapply(p$windows[s3_windows], function(m) sum(m[p$split$test, ]), integer(1))
  }, integer(3)))
  stopifnot(nrow(panels) == 200L, all(counts[,1] == 40L), all(counts[,2] == 120L),
            all(counts[,3] > 0L), all(tapply(panels$seed, panels$replicate,
                                            function(s) length(unique(s))) == 1L))
  colnames(counts) <- s3_windows
  roster <- cbind(panels, counts)
  jobs <- rbind(transform(roster, method = "gls-own", method_seed = seed + 311L),
                transform(roster, method = "gls", method_seed = seed + 622L))
  jobs$dir <- file.path(root, dirname(jobs$path), jobs$method)
  jobs$path <- NULL
  file <- file.path(root, "config.rds")
  cfg <- if (file.exists(file)) readRDS(file)
  if (is.null(cfg) && any(file.exists(file.path(jobs$dir, "job.rds"))))
    stop("Existing Study 3 jobs have no adaptive config.rds. Restore the original configuration.")
  dataset <- readRDS(file.path(data, "config.rds"))
  if (!is.null(cfg) && (!identical(cfg$case,"03-surges") || !identical(cfg$profile,"full") ||
      !identical(cfg$seed,200425L) || !identical(cfg$generator_id,dataset$generator_id) ||
      !identical(cfg$data_config_id,s3_hash(dataset)) ||
      !identical(cfg$runtime$baseline_pooling,"adaptive")))
    stop("The saved config.rds does not identify these full adaptive Study 3 inputs.")
  current <- tryCatch({
    rt <- engine$experiment_runtime()
    rt$baseline_pooling <- "adaptive"
    rt
  }, error = function(e) conditionMessage(e))
  runtime <- if (is.null(cfg)) current else cfg$runtime
  old <- options(bdynets.study.baseline_pooling = "adaptive")
  on.exit(options(old))
  identity <- environment(engine$surge_fit_runner)$experiment_job_identity(
    src, engine$experiment_catalog[["03-surges"]], runtime,
    c("study.R", "../tools/study3-gls.R", "panel-schedule.R"))
  stopifnot(identical(engine$experiment_chain_schedule("03-surges","full"),
    list(n_chains=4L, n_iter=15000L, burn_mcmc=5000L, thin=1L)))
  list(jobs = jobs, bundle = bundle, root = root, paper = paper,
       out = file.path(archive$root, "publication"), identity = identity,
       compatible = is.list(current) && identical(current, runtime),
       runtime = runtime, config = cfg)
}

s3_identity <- function(archive, row) {
  archive$identity(row$method, "full", row$method_seed,
    list(cores=4L, chunk_size=100L, checkpoint_every=100L), row$dir)
}

s3_locked <- function(path) {
  if (!file.exists(path)) return(FALSE)
  lock <- filelock::lock(path, timeout = 0)
  if (is.null(lock)) return(TRUE)
  filelock::unlock(lock)
  FALSE
}

s3_read <- function(archive, row) {
  d <- row$dir
  path <- file.path(d, "job.rds")
  checkpoint <- file.path(d, "checkpoint", "run.rds")
  cached <- file.exists(file.path(d, "scored-posterior.rds"))
  result <- list(status = "new", detail = "", record = NA_character_, scores = NULL)
  if (s3_locked(file.path(d, "worker.lock"))) {
    result$status <- "busy"
    return(result)
  }
  if (file.exists(path)) {
    j <- readRDS(path)
    key <- c("case","scenario","replicate","profile","seed","panel_md5","method","method_seed")
    expected <- s3_identity(archive, row)
    if (!identical(j[key], lapply(row[key], unname)) ||
        !identical(j$execution_controls, expected$details$controls) ||
        !identical(j$identity, expected$details) || !identical(j$fit_id, expected$id))
      stop("Panel, seed, source, runtime or MCMC settings differ from the original job.")
    if (!j$status %in% c("running", "failed", "complete")) stop("Unknown job state.")
    if (j$status == "complete") {
      if (!identical(j$record_id, s3_hash(j[setdiff(names(j), "record_id")])))
        stop("Completed job checksum mismatch.")
      x <- j$scores
      if (!is.data.frame(x) || !all(c(key[1:3], "method","window","metric","cells","value") %in% names(x)))
        stop("Missing score fields.")
      x <- x[x$method == row$method & x$window %in% s3_windows & x$metric == "mae", ]
      if (nrow(x) != 3L || !setequal(x$window, s3_windows) ||
          !all(x$case == row$case & x$scenario == row$scenario & x$replicate == row$replicate) ||
          !all(is.finite(x$value) & x$value >= 0) || !all(x$cells == unlist(row[x$window])))
        stop("Expected three finite continuous MAEs on the frozen target windows.")
      result$record <- j$record_id
      result$status <- "complete"
      result$scores <- x
      return(result)
    }
    result$status <- "retry"
    result$detail <- paste(j$status, j$detail)
  }
  if (cached) {
    result$status <- "rescore"
  } else if (file.exists(checkpoint)) {
    store <- readRDS(checkpoint)$store$path
    if (length(store) != 1L || !dir.exists(store) ||
        normalizePath(dirname(store)) != normalizePath(dirname(checkpoint)))
      stop("Checkpoint draw store is missing or moved. Use the original absolute path.")
    result$status <- "resume"
  }
  result
}

s3_scan <- function(archive, jobs = archive$jobs) {
  records <- lapply(seq_len(nrow(jobs)), function(i)
    tryCatch(s3_read(archive, jobs[i, ]), error = function(e)
      list(status = "invalid", detail = conditionMessage(e), record = NA_character_)))
  for (k in c("status","detail","record"))
    jobs[[k]] <- vapply(records, "[[", character(1), k)
  jobs$diagnostics <- file.exists(file.path(jobs$dir, "diagnostics.csv"))
  list(jobs = jobs, scores = do.call(rbind, lapply(records, "[[", "scores")))
}

s3_inventory <- function(archive, scan) {
  jobs <- scan$jobs
  out <- archive$out
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(out, "inventory.csv")
  tmp <- tempfile(tmpdir = out)
  write.csv(jobs[setdiff(names(jobs),"dir")], tmp, row.names = FALSE)
  if (!file.rename(tmp, path)) stop("Could not write ", path)
  print(ftable(xtabs(~ scenario + method + status, jobs)))
  pairs <- xtabs(I(status == "complete") ~ scenario + replicate, jobs)
  print(data.frame(scenario = rownames(pairs), matched = unname(rowSums(pairs == 2L))))
  message(sum(jobs$status == "complete"), "/400 verified fits. ",
          sum(jobs$status == "complete" & !jobs$diagnostics), " missing diagnostic files.\n", path)
  bad <- jobs$status == "invalid"
  if (any(bad)) message("First invalid job: ", jobs$dir[which(bad)[1]], " - ", jobs$detail[which(bad)[1]])
}
