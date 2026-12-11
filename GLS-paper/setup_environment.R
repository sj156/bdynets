# Install this checkout and its required R dependencies, or check an installation.
# From R, source this file and call setup_gls_environment() at the repository root.
setup_gls_environment <- function(repo_root = ".", check = FALSE,
                                  repos = getOption("repos"), directed_grid = FALSE,
                                  sign_reversal = FALSE, neural = FALSE) {
  pkg <- normalizePath(file.path(repo_root, "bdynets"), winslash = "/", mustWork = TRUE)
  description <- read.dcf(file.path(pkg, "DESCRIPTION"))
  stopifnot(description[1L, "Package"] == "bdynets")
  if (getRversion() < "4.1.0") stop("bdynets requires R 4.1 or later.", call. = FALSE)

  fields <- intersect(c("Depends", "Imports", "LinkingTo"), colnames(description))
  entries <- strsplit(paste(description[1L, fields], collapse = ","), ",", fixed = TRUE)[[1L]]
  deps <- setdiff(trimws(sub("[(].*$", "", entries)), c("R", ""))
  deps <- union(deps, c("processx", "parallelly", "posterior", "knitr", "rmarkdown"))
  if (directed_grid) deps <- union(deps, "glmnet")
  if (neural) deps <- union(deps, "torch")
  has_glmnet_52 <- function() {
    path <- find.package("glmnet", quiet = TRUE)
    length(path) == 1L && read.dcf(file.path(path, "DESCRIPTION"), fields = "Version")[1L] == "5.2"
  }

  if (neural) {
    # torch can try to update a locked namespace binding after a first-time
    # LibTorch install. Check presence here and verify native loading below.
    old_verify <- Sys.getenv("TORCH_VERIFY_LOAD", unset = NA_character_)
    on.exit(if (is.na(old_verify)) Sys.unsetenv("TORCH_VERIFY_LOAD") else
      Sys.setenv(TORCH_VERIFY_LOAD = old_verify), add = TRUE)
    Sys.setenv(TORCH_VERIFY_LOAD = "FALSE")
  }
  if (!check) {
    if ("bdynets" %in% loadedNamespaces())
      stop("Restart R before reinstalling the loaded bdynets package.", call. = FALSE)
    # R adds this directory to its search path on startup once it exists.
    user_libs <- strsplit(Sys.getenv("R_LIBS_USER"), .Platform$path.sep, fixed = TRUE)[[1L]]
    user_libs <- user_libs[nzchar(user_libs) & user_libs != "NULL"]
    lib <- if (length(user_libs)) path.expand(user_libs[1L]) else .libPaths()[1L]
    if (!dir.exists(lib) && !dir.create(lib, recursive = TRUE))
      stop("Cannot create R library: ", lib, call. = FALSE)
    lib <- normalizePath(lib, winslash = "/")
    .libPaths(c(lib, .libPaths()))

    if (!length(repos)) repos <- c(CRAN = "https://cloud.r-project.org")
    repos[repos == "@CRAN@"] <- "https://cloud.r-project.org"
    if (sign_reversal && !has_glmnet_52()) deps <- union(setdiff(deps, "glmnet"), "remotes")
    missing <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) {
      utils::install.packages(missing, lib = lib, repos = repos, dependencies = NA)
      missing <- missing[!vapply(missing, requireNamespace, logical(1), quietly = TRUE)]
      if (length(missing))
        stop("Could not load required dependencies: ", paste(missing, collapse = ", "),
             call. = FALSE)
    }
    if (sign_reversal && !has_glmnet_52())
      remotes::install_version("glmnet", version = "5.2", lib = lib, repos = repos, upgrade = "never")
    if (neural && !torch::torch_is_installed()) torch::install_torch()

    # R CMD INSTALL runs in a child process. Pass along libraries added in R.
    old_libs <- Sys.getenv("R_LIBS", unset = NA_character_)
    on.exit(if (is.na(old_libs)) Sys.unsetenv("R_LIBS") else Sys.setenv(R_LIBS = old_libs), add = TRUE)
    Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
    r <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "R.exe" else "R")
    message("Installing ", pkg, " into ", lib)
    status <- system2(r, c("CMD", "INSTALL", "--preclean", "--clean",
                            shQuote(paste0("--library=", lib)), shQuote(pkg)))
    if (status != 0L) stop("bdynets source installation failed. See the compiler or dependency error above.",
                           call. = FALSE)
  }

  if (!requireNamespace("processx", quietly = TRUE) || !requireNamespace("parallelly", quietly = TRUE))
    stop("Run GLS-paper/setup_environment.R to install the Study 1 scheduling dependencies.", call. = FALSE)
  if (!requireNamespace("bdynets", quietly = TRUE))
    stop("Cannot load bdynets. Run GLS-paper/setup_environment.R without --check to install it.",
         call. = FALSE)
  installed <- getNamespaceVersion("bdynets")
  if (neural && (!requireNamespace("torch", quietly = TRUE) || !torch::torch_is_installed()))
    stop("Run GLS-paper/setup_environment.R --neural to install R torch and LibTorch.")
  if (neural) {
    # A session that loaded torch before installation may still lack native symbols.
    probe <- sprintf(".libPaths(%s); stopifnot(torch::torch_tensor(1)$item() == 1)",
                     paste(deparse(.libPaths()), collapse = " "))
    rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
    if (system2(rscript, c("--vanilla", "-e", shQuote(probe))) != 0L)
      stop("LibTorch failed the CPU tensor check in a fresh R session. See the native loader error above.",
           call. = FALSE)
  }
  if (directed_grid && !requireNamespace("glmnet", quietly = TRUE))
    stop("Run GLS-paper/setup_environment.R --directed-grid to install glmnet for the grid study.")
  if (sign_reversal && (!has_glmnet_52() || !requireNamespace("glmnet", quietly = TRUE)))
    stop("Run GLS-paper/setup_environment.R --sign-reversal to install glmnet 5.2.")
  if (installed != description[1L, "Version"])
    stop("Loaded bdynets ", installed, "; checkout version is ", description[1L, "Version"],
         ". Run setup again from a fresh R session.", call. = FALSE)
  # Some earlier builds have the same version but lack the research workflow APIs.
  required_api <- c("gls_fit_general", "gls_run_grid_study", "gls_load_draws",
                    "bdynets_atomic_write", "gls_lag_predictors", "gls_forecast_metrics",
                    "gls_trajectory_metrics", "gls_poisson_mixture_forecast", "poisson_deviance")
  if (!all(required_api %in% getNamespaceExports("bdynets")) ||
      !all(c("draw_dir", "chunk_size") %in% names(formals(bdynets::gls_fit_general))) ||
      !all(c("draw_dir", "chunk_size") %in% names(formals(bdynets::gls_run_grid_study)))) {
    stop("The loaded bdynets build lacks the storage or evaluation APIs used by the GLS launchers. ",
         "Run Rscript GLS-paper/setup_environment.R from this checkout to reinstall it.",
         call. = FALSE)
  }
  control <- bdynets::gls_control("smoke")
  if (!all(c("discount_update", "local_prior_refresh") %in% names(control)))
    stop("The loaded bdynets build lacks the Study 1 sampler. ",
         "Run Rscript GLS-paper/setup_environment.R from this checkout to reinstall it.",
         call. = FALSE)
  probe <- bdynets::poisson_discount_filter(c(1, 2))
  stopifnot(control$backend == "cpp", length(probe$filtered_mean) == 2L,
            all(is.finite(probe$filtered_mean)))
  location <- getNamespaceInfo("bdynets", "path")
  message("GLS environment ready: bdynets ", installed, " in ", location)
  invisible(location)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (any(!args %in% c("--check", "--directed-grid", "--sign-reversal", "--neural")))
    stop("Usage: Rscript GLS-paper/setup_environment.R [--check] [--directed-grid] [--sign-reversal] [--neural]", call. = FALSE)
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- dirname(dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE), mustWork = TRUE)))
  setup_gls_environment(root, check = "--check" %in% args, directed_grid = "--directed-grid" %in% args,
                        sign_reversal = "--sign-reversal" %in% args, neural = "--neural" %in% args)
}

