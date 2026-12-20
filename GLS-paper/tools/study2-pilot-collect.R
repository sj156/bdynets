# From the same checkout with its bdynets package installed, run
# Rscript --vanilla GLS-paper/tools/study2-pilot-collect.R \
#   --root=/returns/A --root=/returns/B --data-root=/frozen --output=/review
# Roots contain study2-pilot/pilot (or study2-pilot/smoke with --profile=smoke).
# Supply the common study2-pilot/panels tree under --data-root or under each
# return root. Only job.rds and result.rds are needed from each fit directory.
# A missing job is pending. No files in the return trees are modified.
pilot_merge <- function(args, here) {
  if (any(!grepl("^--(root|output|data-root|profile)=.+$", args)))
    stop("Use --root=PATH [--root=PATH ...] --output=PATH [--data-root=PATH] [--profile=pilot|smoke]")
  values <- function(key) {
    prefix <- paste0("--", key, "=")
    substring(args[startsWith(args, prefix)], nchar(prefix) + 1L)
  }
  roots <- normalizePath(values("root"), mustWork = TRUE)
  output <- path.expand(values("output"))
  data <- values("data-root")
  profile <- values("profile")
  if (!length(profile)) profile <- "pilot"
  if (!length(roots) || anyDuplicated(roots) || length(output) != 1L || length(data) > 1L ||
      length(profile) != 1L || !profile %in% c("pilot", "smoke"))
    stop("Use distinct --root values, one --output and at most one --data-root and --profile.")
  if (length(data)) data <- rep(normalizePath(data, mustWork = TRUE), length(roots)) else data <- roots
  scripts <- file.path(dirname(here), "directed-grid", "paired-panel", "scripts")
  for (f in c("run.R", "fit.R", "report.R")) source(file.path(here, f), local = TRUE)
  bundle <- dirname(dirname(dirname(here)))
  lib <- file.path(bundle, "library")
  marker <- file.path(lib, "pilot-source.rds")
  if (file.exists(marker) || file.exists(file.path(bundle, "SHA256.csv"))) {
    if (!file.exists(marker) || !identical(readRDS(marker), pilot_source_hash(here, scripts)) ||
        !file.exists(file.path(lib, "bdynets", "DESCRIPTION")))
      stop("Run study2-pilot-machine.R --action=setup in a fresh bundle first.")
    .libPaths(c(lib, .libPaths()))
  }
  expected <- pilot_runtime(here, scripts)
  # Match both metrics.R files by position. The remaining code hashes cover
  # machine-specific installed R databases and shared libraries.
  script_ix <- seq_along(pilot_script_files(here, scripts))
  design <- expected$code[c("design.R", "generate_grid.R")]
  host_record <- function(rt, root) {
    if (!identical(rt$source_hash, expected$source_hash) ||
        !identical(rt$code[script_ix], expected$code[script_ix]) ||
        !identical(rt$packages, expected$packages) || !identical(rt$rng, expected$rng))
      stop("Source, script, package version or RNG mismatch in ", root)
    binary <- rt$code[-script_ix]
    if (!length(binary) || any(!grepl("^[a-f0-9]{64}$", binary)) ||
        length(rt$platform) != 1L || length(rt$R) != 1L)
      stop("Incomplete runtime record in ", root)
    data.frame(root = root, runtime_hash = pilot_hash(rt), R = rt$R, platform = rt$platform,
      source_hash = rt$source_hash, scripts_hash = pilot_hash(rt$code[script_ix]),
      installed_hash = pilot_hash(binary), rng = paste(rt$rng, collapse = "/"),
      as.list(rt$packages), row.names = NULL)
  }
  plan <- pilot_plan(profile, 1:10, pilot_cases, pilot_models$model)
  plan$root <- plan$runtime_hash <- plan$result_hash <- plan$error <- NA_character_
  plan$checkpoint_every <- NA_integer_
  plan$retention <- NA_character_
  results <- vector("list", nrow(plan))
  hosts <- list()
  panel_hashes <- list()
  checked <- list()
  relative <- file.path(plan$case_id, sprintf("rep-%03d", plan$replicate), plan$model)
  for (k in seq_along(roots)) {
    parent <- file.path(roots[k], "study2-pilot", profile)
    folders <- file.path(parent, relative)
    jobs <- file.path(folders, "job.rds")
    found <- file.exists(jobs)
    if (!any(found)) stop("No job records in ", parent)
    if (any(!found & file.exists(file.path(folders, "result.rds"))))
      stop("Compact result without a job record in ", parent)
    overlap <- which(found & !is.na(plan$root))
    if (length(overlap)) stop("Overlapping job in multiple roots: ", relative[overlap[1L]])
    config <- list(profile = profile, design = design,
                   data = file.path(data[k], "study2-pilot", "panels"))
    for (i in which(found)) {
      row <- plan[i, ]
      job <- readRDS(jobs[i])
      id <- job$identity
      rt <- id$runtime
      hosts[[length(hosts) + 1L]] <- host_record(rt, roots[k])
      config$runtime <- rt
      config$every <- id$checkpoint_every
      config$retention <- id$retention
      stopifnot(length(config$every) == 1L, config$every > 0,
                length(config$retention) == 1L, config$retention %in% c("compact", "full"))
      key <- paste(row$case_id, row$replicate)
      # Read the large frozen panel only once per data root, retaining just
      # the verified hash and the cross-link identities needed below.
      cache_key <- file.path(config$data, key)
      if (is.null(checked[[cache_key]])) {
        saved <- pilot_input(config, row)
        checked[[cache_key]] <- list(hash = saved$hash,
          input = saved$input[c("pairs", "truth_type")])
      }
      panel <- checked[[cache_key]]
      if (!is.null(panel_hashes[[key]]) && !identical(panel_hashes[[key]], panel$hash))
        stop("Different frozen panels across roots for ", key)
      panel_hashes[[key]] <- panel$hash
      expected_id <- pilot_id(config, row, panel$hash)
      result <- pilot_read(folders[i], expected_id, job)
      if (!is.null(result)) {
        control <- pilot_control(profile, row$replicate, row$case_id, row$model)
        cross <- panel$input$truth_type != "self"
        if (!identical(result$configuration, control) ||
            !identical(result$links$source, panel$input$pairs$source[cross]) ||
            !identical(result$links$target, panel$input$pairs$target[cross]) ||
            !identical(result$links$truth_type, panel$input$truth_type[cross]) ||
            !setequal(result$chains$chain, as.character(1:4)) ||
            any(result$chains$retained != control$n_iter - control$burn_mcmc))
          stop("Incompatible settings, links or chains in ", folders[i])
        results[[i]] <- result
        plan$result_hash[i] <- job$hash
      }
      plan$status[i] <- job$status
      plan$root[i] <- roots[k]
      plan$runtime_hash[i] <- pilot_hash(rt)
      plan$checkpoint_every[i] <- config$every
      plan$retention[i] <- config$retention
      if (!is.null(job$error)) plan$error[i] <- job$error
    }
  }
  if (profile == "smoke") {
    keep <- plan$replicate %in% plan$replicate[!is.na(plan$root)]
    plan <- plan[keep, ]
    results <- results[keep]
  }
  tables <- pilot_report(plan, results, output)
  export <- function(name, rows) bdynets::bdynets_atomic_write(file.path(output, name),
    function(path) write.csv(rows, path, row.names = FALSE))
  export("runtimes.csv", unique(do.call(rbind, hosts)))
  links <- lapply(Filter(Negate(is.null), results), function(z)
    data.frame(profile = z$profile, replicate = z$replicate, case_id = z$case_id,
               model = z$model, panel_hash = z$panel_hash, z$links))
  export("links_by_replicate.csv", if (length(links)) do.call(rbind, links) else data.frame())
  invisible(tables)
}

if (sys.nframe() == 0L) {
  path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  entry <- normalizePath(gsub("~+~", " ", path, fixed = TRUE))
  pilot_merge(commandArgs(TRUE), file.path(dirname(dirname(entry)), "experiments", "study2-pilot"))
}
