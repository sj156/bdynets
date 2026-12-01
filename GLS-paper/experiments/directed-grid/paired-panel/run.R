# Generate a paired replicate, reproduce the first panel, or render its archived summaries.
args <- commandArgs(TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
section <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE), winslash = "/"))
usage <- paste("Rscript run.R report|generate|gls|lasso|collect|full [output-directory] [seed]",
  "report     Rebuild the tables and figures from the compact reference results.",
  "generate   Create the six paired inputs for all methods.",
  "gls        Fit and score the three GLS models on frozen inputs.",
  "lasso      Fit and score Poisson lasso on frozen inputs.",
  "collect    Combine completed GLS and lasso results and plot.",
  "full       Generate data, fit four models per condition, score and plot.",
  sep = "\n")
if (identical(args, "--help")) {
  cat(usage, "\n")
  quit(status = 0L)
}
if (!length(args) || length(args) > 3L || !args[1L] %in% c("report", "generate", "gls", "lasso", "collect", "full"))
  stop(usage, call. = FALSE)
action <- args[1L]
reference <- file.path(section, "reference")
scripts <- file.path(section, "scripts")
seed <- if (length(args) == 3L) suppressWarnings(as.integer(args[3L])) else 20261130L
if (length(args) == 3L && (action == "report" || !grepl("^[0-9]+$", args[3L]) ||
    is.na(seed) || seed < 1L)) stop(usage, call. = FALSE)
out <- if (length(args) >= 2L) args[2L] else
  file.path(section, "output", if (action == "report") "archived" else "panel_001_q015")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out, winslash = "/", mustWork = TRUE)
sys.source(file.path(scripts, "summarise_grid.R"), envir = globalenv())
sys.source(file.path(scripts, "plot_trajectories.R"), envir = globalenv())

render_reference <- function() {
  target <- file.path(out, "evaluation")
  dir.create(target, showWarnings = FALSE)
  if (file.exists(file.path(out, "inputs")) || file.exists(file.path(out, "fits")))
    stop("Use a separate output directory when rendering archived summaries.")
  paths <- setdiff(list.files(reference, "[.]csv$", full.names = TRUE),
                   file.path(reference, "primary_comparison.csv"))
  if (!all(file.copy(paths, target, overwrite = TRUE))) stop("Could not copy archived tables.")
  read_table <- function(name) read.csv(file.path(target, paste0(name, ".csv")))
  core <- grid_primary_comparison(list(scores = read_table("scores"), recovery = read_table("recovery")))
  original <- read.csv(file.path(reference, "primary_comparison.csv"))
  stopifnot(isTRUE(all.equal(core, original)))
  write.csv(core, file.path(target, "primary_comparison.csv"), row.names = FALSE)
  save_grid_plot(target, "test_deviance_by_support", 11.5, 7.1,
                 grid_plot_paths, read_table("path"))
  save_grid_plot(target, "active_trajectory_recovery", 10.1, 5.5,
                 grid_plot_recovery, read_table("recovery"))
  save_trajectory_figures(read_table("trajectories"), target)
  message("Wrote the archived results to ", target)
}

prepare_panel <- function() {
  source(file.path(scripts, "generate_grid.R"), local = TRUE)
  input_dir <- file.path(out, "inputs")
  if (!dir.exists(input_dir)) {
    # Publish inputs only after all six conditions and calibration checks finish.
    stage <- tempfile("panel-", tmpdir = out)
    dir.create(stage)
    on.exit(unlink(stage, recursive = TRUE), add = TRUE)
    save_grid_inputs(stage, seed)
    for (name in c("generator_summary.csv", "pilot_calibration.csv"))
      if (!file.copy(file.path(stage, name), out, overwrite = TRUE))
        stop("Could not write ", name)
    if (!file.rename(file.path(stage, "inputs"), input_dir))
      stop("Could not publish the generated panel.")
  }
  summary_file <- file.path(out, "generator_summary.csv")
  expected <- read.csv(file.path(section, "first-panel-q015.csv"))
  count_hashes <- if (seed == 20261130L) setNames(expected$md5, expected$case) else {
    saved <- read.csv(file.path(input_dir, "count_checksums.csv"))
    setNames(saved$md5, saved$case_id)
  }
  actual <- read.csv(summary_file)
  stopifnot(identical(actual$case, expected$case), identical(actual$signal, expected$signal),
            isTRUE(all.equal(actual$gain, expected$gain, tolerance = 1e-7)),
            seed != 20261130L || isTRUE(all.equal(actual, expected[names(actual)], tolerance = 1e-7)),
            file.exists(file.path(out, "pilot_calibration.csv")))
  for (id in case_ids) {
    panel <- readRDS(file.path(input_dir, paste0(id, ".rds")))
    # Column-major, little-endian integer counts give the same fingerprint
    # across R serialization versions and compression libraries.
    checksum <- grid_count_checksum(panel$Y)
    stopifnot(identical(panel$case_id, id), panel$signal == expected$signal[expected$case == id],
              identical(panel$metadata$seed, seed),
              identical(panel$metadata$final_noise_seed, actual$noise_seed[actual$case == id]),
              identical(checksum, unname(count_hashes[id])),
              identical(panel$split, split_grid), identical(dim(panel$Y), c(1800L, 24L)),
              nrow(panel$pairs) == 576L,
              sum(rowSums(panel$truth_theta^2) > 0) == if (id == "null") 0L else 44L)
  }
  message("Verified the six panel inputs in ", input_dir)
}

run_script <- function(file, ...) {
  r <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  status <- system2(r, c("--vanilla", shQuote(file.path(scripts, file)),
                         vapply(list(...), shQuote, character(1L))))
  if (status != 0L) stop(file, " failed (exit ", status, "). See the preceding output.")
}

if (action == "report") {
  render_reference()
} else {
  Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
  if (!requireNamespace("bdynets", quietly = TRUE))
    stop("Install bdynets from this checkout using GLS-paper/setup_environment.R.")
  if (action %in% c("full","lasso") && !requireNamespace("glmnet", quietly = TRUE))
    stop("The lasso benchmark requires glmnet. Install it with install.packages('glmnet').")
  if (action %in% c("gls","lasso","collect") && !dir.exists(file.path(out,"inputs")))
    stop("Generate the shared paired panel before running this arm.")
  tryCatch(prepare_panel(), error = function(e) {
    # Distinguish a non-generatable panel from an installation, I/O or model error.
    if (action != "generate" || !conditionMessage(e) %in%
        c("Unstable grid DGP.", "No source available for the requested rewiring.")) stop(e)
    message(conditionMessage(e))
    quit(status = 42L)
  })
  if (action %in% c("full","gls","lasso")) {
    methods <- if (action=="gls") setdiff(names(method_labels),"lasso") else
      if (action=="lasso") "lasso" else names(method_labels)
    for (id in names(condition_labels)) {
      input <- file.path(out, "inputs", paste0(id, ".rds"))
      for (method in methods) {
        folder <- file.path(out, "fits", id, method)
        if (method == "lasso") run_script("fit_lasso.R", input, folder) else
          run_script("fit_grid.R", input, folder, method, "formal", "learn")
        run_script("score_grid.R", input, file.path(folder, "fit.rds"), file.path(folder, "score.rds"))
      }
    }
  }
  if (action %in% c("full","collect")) {
    summarise_grid(out)
    run_script("plot_trajectories.R", out)
  }
}
