# Durable records and locks shared by the small Study 2 drivers.
s2_save <- function(value, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  bdynets::bdynets_atomic_write(path, function(tmp) saveRDS(value, tmp))
}
s2_hash <- function(path) setNames(vapply(path, function(p)
  digest::digest(file = p, algo = "sha256"), character(1)), names(path))
s2_lock <- function(path, wait = FALSE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  lock <- filelock::lock(path, timeout = if (wait) Inf else 0)
  if (is.null(lock)) stop("Another process is using ", path)
  lock
}
s2_stage <- function(folder, identity, work, reuse_vanilla = FALSE) {
  lock <- s2_lock(file.path(folder, "job.lock"))
  on.exit(filelock::unlock(lock))
  record <- file.path(folder, "job.rds")
  if (file.exists(record)) {
    old <- readRDS(record)
    check <- unique(c(names(old$identity),names(identity)))
    if (reuse_vanilla && identical(old$status,"complete")) check <- setdiff(check,"runtime")
    if (!identical(old$identity[check], identity[check]))
      stop("Saved settings differ in ", folder, "; use a new output directory.")
    if (identical(old$status, "complete")) {
      if (!identical(old$hashes, s2_hash(setNames(file.path(folder, names(old$hashes)), names(old$hashes)))))
        stop("Saved outputs changed in ", folder)
      return(old$value)
    }
  }
  job <- list(identity = identity, status = "running", started = Sys.time())
  s2_save(job, record)
  tryCatch({
    value <- work()
    # Fingerprint scientific results, excluding mutable locks and diagnostic logs.
    paths <- list.files(folder, recursive = TRUE, pattern = "[.](rds|csv|pt|json)$")
    paths <- paths[basename(paths) != "job.rds"]
    job$status <- "complete"; job$value <- value
    job$hashes <- s2_hash(setNames(file.path(folder, paths), paths))
    job$elapsed_seconds <- as.numeric(difftime(Sys.time(), job$started, units = "secs"))
    s2_save(job, record)
    value
  }, error = function(e) {
    job$status <- "failed"; job$error <- conditionMessage(e)
    s2_save(job, record)
    stop(e)
  })
}
s2_script <- function(path, args, log) {
  exe <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  status <- system2(exe, c("--vanilla", shQuote(path), vapply(as.character(args), shQuote, character(1))),
                    stdout = log, stderr = log)
  if (status != 0L) stop(basename(path), " failed; see ", log, "\n",
    paste(tail(readLines(log, warn = FALSE), 6L), collapse = "\n"))
}
s2_runtime <- function(here) {
  pkg <- find.package("bdynets")
  sources <- c(list.files(here, pattern = "[.]R$", full.names = TRUE),
    list.files(file.path(dirname(here), "directed-grid"), pattern = "[.](R|c)$",
      recursive = TRUE, full.names = TRUE),
    list.files(file.path(dirname(here), "01-graph-error"), pattern = "^neural-.*[.]R$", full.names = TRUE))
  binaries <- list.files(file.path(pkg, c("R", "libs")), recursive = TRUE, full.names = TRUE)
  experiments <- dirname(here)
  source(file.path(experiments,"results-layout.R"), local=TRUE)
  if (flat_results()) sources <- c(sources,file.path(experiments,"results-layout.R"))
  code <- layout_legacy_ids(s2_hash(sort(sources)),experiments)
  list(R = as.character(getRversion()), platform = R.version$platform,
    package = as.character(utils::packageVersion("bdynets")),
    package_hashes = unname(s2_hash(binaries)), code = unname(code))
}
s2_bind <- function(rows) {
  rows <- Filter(function(x) is.data.frame(x) && nrow(x) > 0L, rows)
  if (!length(rows)) return(data.frame())
  columns <- unique(unlist(lapply(rows, names)))
  do.call(rbind, lapply(rows, function(x) {
    for (n in setdiff(columns, names(x))) x[[n]] <- NA
    x[columns]
  }))
}
