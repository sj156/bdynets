# Shared entry point for the Chicago GLS and competitor drivers in GLS-paper/tools.
chicago_arm_cli <- function(arm, entry, args) {
  arm <- match.arg(arm, c("gls", "competitors"))
  options <- list(action = "plan", cores = if (arm == "gls") "10" else "6",
                  `results-dir` = "~/bdynets-results")
  if (any(!grepl("^--[^=]+=.+$", args))) stop("Use --name=value options.", call. = FALSE)
  keys <- sub("^--([^=]+)=.*$", "\\1", args)
  if (anyDuplicated(keys) || any(!keys %in% names(options)))
    stop("Use --action, --cores and --results-dir at most once each.", call. = FALSE)
  options[keys] <- as.list(sub("^--[^=]+=", "", args))
  action <- options$action
  if (!action %in% c("plan", "run", "report"))
    stop("Choose --action=plan, run or report.", call. = FALSE)
  cores <- suppressWarnings(as.numeric(options$cores))
  if (!is.finite(cores) || cores < 1 || cores != floor(cores) || cores > .Machine$integer.max)
    stop("--cores must be a positive integer.", call. = FALSE)
  parent <- path.expand(options[["results-dir"]])
  if (!grepl("^(/|[A-Za-z]:[/\\\\])", parent))
    stop("--results-dir must be an absolute results parent.", call. = FALSE)
  out <- file.path(sub("/+$", "", parent), "chicago-crime")
  paper <- dirname(dirname(entry))
  application <- file.path(paper, "applications", "chicago-crime")
  formal <- file.path(application, "formal")
  workers <- as.integer(min(cores, if (arm == "gls") 10L else 6L))

  message("Chicago results: ", out)
  if (action == "plan") {
    cat("552 blocks. Training 2011–2013, validation 2014, evaluation 2015. One-month-ahead forecasts.\n")
    if (arm == "gls") {
      cat("Package setup from the checkout: Rscript GLS-paper/setup_environment.R\n",
          "Fits: vanilla GLS and hierarchical adaptive GLS, sequentially.\n",
          "The archived shared-slope pilot uses an earlier baseline. See GLS-paper/manuscript.\n",
          "Each fit: 10 chains, 12,000 iterations per chain, 6,000 warmup, thinning 5.\n",
          "2,000 predictive draws per model, seed 20261212. Maximum chain workers per fit: ",
          workers, ".\n", sep = "")
    } else {
      cat("PNAR(1) and PNAR(2) with pooled or block-specific coefficients.\n",
          "Two further pooled fits include the trailing 12-month local-history predictor.\n",
          "Up to ", workers, " of the six fits run at once, one model per worker.\n",
          "PNAR selection uses 2014 RMSE. Also run sa-PGSS, Graph WaveNet and STGCN.\n", sep = "")
    }
    cat("Either driver builds the joint report from saved outputs with --action=report.\n")
    return(invisible(out))
  }

  # These limits take effect when the fresh fitting process starts.
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
             VECLIB_MAXIMUM_THREADS = "1", MKL_NUM_THREADS = "1", BLIS_NUM_THREADS = "1",
             R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  step <- function(file, ...) {
    status <- system2(rscript, shQuote(c("--vanilla", file.path(formal, file), ...)))
    if (status != 0L) stop(file, " exited with status ", status, call. = FALSE)
  }

  if (action == "report") {
    step("report.R", out)
  } else if (arm == "gls") {
    if (!requireNamespace("bdynets", quietly = TRUE) ||
        !all(c("lags", "lag_counts") %in% names(formals(bdynets::gls_fit_general))) ||
        !isTRUE(bdynets::gls_control("quick")$hybrid_sampler))
      stop("Install this checkout with Rscript GLS-paper/setup_environment.R.", call. = FALSE)
    for (model in c("gls", "adaptive_gls")) {
      step("model.R", paste0("--model=", model), paste0("--data=", application),
           paste0("--out=", out), paste0("--workers=", workers))
    }
  } else {
    step("competitors.R", paste0("--data=", application), paste0("--out=", file.path(out, "competitors", "pnar")),
         paste0("--cores=", as.integer(cores)))
    step("competitors/run.R", application, out, "full", as.character(workers))
  }
  invisible(out)
}
