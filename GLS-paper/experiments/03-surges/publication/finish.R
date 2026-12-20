# One method and one condition per invocation. This avoids a Cartesian product
# of missing IDs, scenarios and methods. Reuse the original scheduler and locks.
s3_free <- function(archive) {
  volume <- if (dir.exists(archive$root)) archive$root else dirname(archive$out)
  free <- as.numeric(ps::ps_disk_usage(volume)$available) / 1024^3
  if (length(free) != 1L || !is.finite(free)) stop("Cannot determine free space on the results volume.")
  free
}

s3_batch <- function(jobs, cores, free, reserve) {
  if (any(jobs$status %in% c("invalid","busy"))) stop("Resolve invalid or locked jobs before resuming.")
  pending <- jobs[jobs$status != "complete", ]
  if (!nrow(pending)) return(pending)
  # Reserve headroom for concurrent draw stores. Recheck while each batch runs.
  slots <- min(cores %/% 4L, floor((free - reserve) / 2))
  if (slots < 1L) stop(sprintf("Disk guard: %.1f GiB available. Need %.1f GiB to start a batch.",
                               free, reserve + 2), call. = FALSE)
  priority <- match(pending$status, c("rescore", "resume", "retry", "new"))
  pending <- pending[order(priority, pending$method != "gls-own", pending$replicate), ]
  same <- pending$method == pending$method[1] & pending$scenario == pending$scenario[1]
  head(pending[same, ], slots)
}

s3_command <- function(archive, batch) {
  c("--vanilla", file.path(archive$paper, "tools", "study3-gls.R"),
    "--action=run", "--profile=full", "--model=adaptive", "--resume=true",
    paste0("--results-dir=", archive$bundle), paste0("--cores=", 4L * nrow(batch)),
    paste0("--scenario=", batch$scenario[1]), paste0("--method=", batch$method[1]),
    paste0("--replicate=", paste(batch$replicate, collapse=",")))
}

s3_launch <- function(archive, batch, reserve) {
  args <- s3_command(archive, batch)
  message(format(Sys.time()), "  ", paste(tail(args, 4), collapse=" "))
  worker <- processx::process$new(file.path(R.home("bin"), "Rscript"), args,
                                 stdout = "", stderr = "", cleanup_tree = TRUE)
  on.exit(if (worker$is_alive()) worker$kill_tree(), add = TRUE)
  while (worker$is_alive()) {
    worker$wait(timeout = 5000L)
    if (worker$is_alive() && s3_free(archive) < reserve)
      stop("Disk guard stopped this batch. Free space, then repeat run to resume committed checkpoints.")
  }
  if (worker$get_exit_status() != 0L)
    stop("Study 3 worker failed. See the error above. Repeat check before resuming.", call. = FALSE)
}

s3_finish <- function(archive, scan, cores, reserve) {
  if (all(scan$jobs$status == "complete")) return(scan)
  if (!archive$compatible)
    stop("Use the original Linux R installation and library. The saved runtime does not match.")
  cores <- min(cores, unname(parallelly::availableCores(logical = FALSE)))
  if (cores < 4L) stop("The original four-chain jobs need four available cores per fit.")
  # Re-read the roster after each batch, including a batch interrupted by an error.
  repeat {
    batch <- s3_batch(scan$jobs, cores, s3_free(archive), reserve)
    if (!nrow(batch)) return(scan)
    tryCatch(s3_launch(archive, batch, reserve), finally = {
      scan <- s3_scan(archive)
      s3_inventory(archive, scan)
    })
    if (!all(scan$jobs$status[match(batch$dir, scan$jobs$dir)] == "complete"))
      stop("A scheduled job did not produce a verified score record. See inventory.csv.")
  }
}

s3_report <- function(archive, scan) {
  if (nrow(scan$jobs) != 400L || any(scan$jobs$status != "complete"))
    stop("No final table created. Complete and verify all 400 adaptive fits first.", call. = FALSE)
  out <- archive$out
  tmp <- tempfile(".report-", tmpdir = out)
  if (!dir.create(tmp)) stop("Cannot stage the results.")
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  results <- study3_tables(scan$scores, tmp)
  d <- study3_diagnostics(scan$jobs, tmp)
  counts <- function(x) sprintf("%d passed, %d flagged, %d missing or incomplete",
                                sum(x == "pass"), sum(x == "flag"), sum(x == "missing"))
  text <- c("Study 3. Forecasts after upstream surges", "",
    "The analysis retains all 400 continuous adaptive GLS fits on 200 frozen panels.",
    "Each chain ran for 15,000 iterations including 5,000 warmup iterations.",
    "Four chains per fit used 40,000 retained draws in total.",
    "Primary outcome is downstream count MAE one period after upstream onset.",
    "Early covers periods 1 to 3, including the primary window. Quiet excludes",
    "periods 0 to 12 from source onset and excludes target-local surges.",
    "Event labels define scoring windows only. First and Early include local overlaps.",
    "A positive gain favors the network. The adjusted gain compares that gain",
    "with and without transmission within each replicate and local condition.",
    "For each contrast, SE is the SD of 50 paired differences divided by sqrt(50).",
    "", "Review sampling diagnostics before publication. Warnings do not remove fits.",
    "The historical screen uses R-hat at most 1.01 and bulk ESS at least 400.",
    paste("Across all monitored parameters,", counts(d$status)),
    paste("For network RMS alone,", counts(d$network_status)),
    "The diagnostic CSVs also show available tail ESS and discount changes.",
    "The main table requires the LaTeX booktabs package.")
  writeLines(text, file.path(tmp, "README.txt"))
  write.csv(scan$jobs[setdiff(names(scan$jobs),"dir")], file.path(tmp,"fits.csv"),row.names=FALSE)
  write.csv(scan$scores, file.path(tmp, "window-scores.csv"),row.names=FALSE)
  writeLines(capture.output(dput(archive$runtime)), file.path(tmp,"fitting-runtime.txt"))
  # Version the compact output by its contents. A failed check cannot replace
  # a previous complete report. Draw stores and machine paths stay on Linux.
  files <- list.files(tmp)
  id <- substr(s3_hash(setNames(unname(tools::md5sum(file.path(tmp,files))),files)), 1L, 12L)
  name <- paste0("study3-results-", id)
  dest <- file.path(out, name)
  if (dir.exists(dest)) {
    if (!identical(unname(tools::md5sum(file.path(dest,files))),
                   unname(tools::md5sum(file.path(tmp,files)))))
      stop("A previous export differs on disk. Move that export aside and repeat report.")
  } else if (!file.rename(tmp, dest)) stop("Could not publish ", dest)
  previous <- setwd(out)
  on.exit(setwd(previous), add = TRUE)
  pack <- tempfile(".pack-", tmpdir = out)
  on.exit(unlink(pack), add = TRUE)
  if (utils::tar(pack, file.path(name, files), compression = "gzip", tar = "internal") != 0L ||
      !file.rename(pack, paste0(dest, ".tar.gz"))) stop("Could not package the results.")
  print(results$summary[results$summary$window == "first", c("scenario","n","own","network","gain","se")],
        row.names=FALSE, digits=4)
  message("Fit diagnostics: ", counts(d$status), ". Network RMS: ", counts(d$network_status),
          ".\nReview diagnostics-summary.csv before publication.\nCompact results: ", dest, ".tar.gz")
}
