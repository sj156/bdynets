# Separate entry point for the 40-panel, 240-fit overlap pilot.
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1,
           VECLIB_MAXIMUM_THREADS = 1, BLIS_NUM_THREADS = 1)
entry <- normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))
here <- file.path(dirname(dirname(entry)), "experiments", "study2-pilot")
scripts <- normalizePath(file.path(dirname(here), "directed-grid", "paired-panel", "scripts"))
pilot_source <- function(here) {
  source(file.path(dirname(here), "study2", "io.R"))
  for (name in c("fit.R", "design.R", "metrics.R", "report.R", "run.R"))
    source(file.path(here, name))
}
pilot_source(here)

pilot_main <- function(args) {
  if (any(!grepl("^--[a-z-]+=.+$", args))) stop("Use --option=value")
  keys <- sub("^--([^=]+)=.*$", "\\1", args)
  allowed <- c("action","profile","results-dir","output","data-root","cores","workers",
               "model","case","replicate","checkpoint-every","retention","min-free-gib","html")
  if (anyDuplicated(keys) || any(!keys %in% allowed) || all(c("results-dir","output") %in% keys))
    stop("Invalid or repeated options. Choose --results-dir or --output. Options: ",
         paste(allowed, collapse = ", "))
  opt <- setNames(sub("^--[^=]+=", "", args), keys)
  arg <- function(name, default) if (name %in% keys) opt[[name]] else default
  one <- function(name, choices) {
    value <- arg(name, choices[1L])
    if (!value %in% choices) stop("Invalid --", name)
    value
  }
  positive <- function(name, default) {
    value <- as.character(arg(name, default))
    if (!grepl("^[1-9][0-9]*$", value) || as.double(value) > .Machine$integer.max)
      stop("Expected positive integer --", name)
    as.integer(value)
  }
  select <- function(name, choices) {
    x <- strsplit(arg(name, paste(choices, collapse = ",")), ",", fixed = TRUE)[[1L]]
    if (!length(x) || !all(x %in% choices) || anyDuplicated(x)) stop("Invalid --", name)
    x
  }
  profile <- one("profile", c("pilot", "smoke"))
  action <- one("action", c("plan", "data", "run", "report"))
  retention <- one("retention", c("compact", "full"))
  html <- one("html", c("no","yes")) == "yes"
  cases <- select("case", pilot_cases)
  models <- select("model", pilot_models$model)
  reps <- unlist(lapply(strsplit(arg("replicate", if (profile == "smoke") "1" else "1:10"),
                                ",", fixed = TRUE)[[1L]], function(x) {
    if (!grepl("^([1-9]|10)(:([1-9]|10))?$", x)) stop("Use --replicate=1:10 or --replicate=1,3")
    ids <- as.integer(strsplit(x, ":", fixed = TRUE)[[1L]])
    seq.int(ids[1L], tail(ids, 1L))
  }))
  if (anyDuplicated(reps)) stop("Duplicate replicate")
  plan <- pilot_plan(profile, reps, cases, models)
  cores <- positive("cores", 12L)
  workers <- min(positive("workers", max(1L, cores %/% 4L)), nrow(plan))
  if (workers > cores) stop("--workers exceeds --cores")
  chain_cores <- min(4L, cores %/% workers)
  root <- arg("output", arg("results-dir", ""))
  if (!nzchar(root) && action != "plan") stop("Specify --results-dir=PATH or --output=PATH")
  root <- path.expand(root)
  output <- file.path(root, "study2-pilot", profile)
  every <- positive("checkpoint-every", if (profile == "pilot") 250L else 7L)
  free <- positive("min-free-gib", if (profile == "pilot") 12L else 1L)
  message(profile, " | ", length(reps) * length(cases), " panels | ", nrow(plan),
    " fits | ", nrow(plan)*4L, " chains | ",
    if (profile == "pilot") "15000 iterations (5000 warmup)" else "24 iterations (12 warmup)",
    " | ", workers, " jobs x ", chain_cores, " chain workers | ", retention)
  if (nzchar(root)) message("Output: ", output)
  if (action == "plan") {
    print(pilot_models[pilot_models$model %in% models, ], row.names = FALSE)
    return(invisible(plan))
  }
  if (!exists(".gls_study_retire_chunks", asNamespace("bdynets"), inherits = FALSE))
    stop("Install bdynets from this checkout first.")
  config <- list(here = here, scripts = scripts, profile = profile, retention = retention,
    data = file.path(path.expand(arg("data-root", root)), "study2-pilot", "panels"),
    output = output, every = every, chain_cores = chain_cores, min_free = free,
    runtime = pilot_runtime(here, scripts))
  config$design <- config$runtime$code[c("design.R", "generate_grid.R")]
  if (action %in% c("data", "run")) {
    for (rep in reps) pilot_data(config, rep, cases)
    message("Verified ", length(reps)*length(cases), " matched panels")
  }
  if (action == "run") {
    if (!requireNamespace("ps", quietly = TRUE)) stop("Install ps for the free-space guard.")
    tasks <- lapply(seq_len(nrow(plan)), function(i) plan[i, ])
    if (workers == 1L) {
      for (row in tasks) pilot_job(row, config)
    } else {
      pool <- parallel::makePSOCKcluster(workers, outfile = "")
      on.exit(parallel::stopCluster(pool))
      parallel::clusterCall(pool, function(paths, loader, dir) {
        .libPaths(paths)
        loader(dir)
        TRUE
      }, .libPaths(), pilot_source, here)
      parallel::parLapplyLB(pool, tasks, pilot_job, config = config, chunk.size = 1L)
    }
  }
  if (action == "report") {
    pilot_collect(config, plan)
    if (html) {
      dest <- normalizePath(file.path(output, "reports"))
      rmarkdown::render(file.path(here, "report.Rmd"), params = list(report_dir = dest),
        output_dir = dest, intermediates_dir = dest, quiet = TRUE)
    }
  }
  invisible(NULL)
}
pilot_main(commandArgs(TRUE))
