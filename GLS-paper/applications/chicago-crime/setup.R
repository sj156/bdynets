# Install the bundled source package into the Chicago application library.
setup_chicago <- function(root) {
  archive <- file.path(root, "bdynets-source.tar.gz")
  if (!file.exists(archive))
    stop("Missing package archive: ", archive, call. = FALSE)
  member <- grep("^(\\./)?bdynets/DESCRIPTION$", utils::untar(archive, list = TRUE), value = TRUE)
  if (length(member) != 1L) stop("Expected bdynets/DESCRIPTION in ", archive, call. = FALSE)
  scratch <- tempfile("chicago-description-")
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  utils::untar(archive, files = member, exdir = scratch)
  description <- read.dcf(file.path(scratch, member))
  stopifnot(description[1, "Package"] == "bdynets")
  fields <- intersect(c("Depends", "Imports", "LinkingTo"), colnames(description))
  requirements <- trimws(unlist(strsplit(description[1, fields], ",", fixed = TRUE)))
  # R CMD INSTALL enforces R and package version constraints in DESCRIPTION.
  packages <- sub("[[:space:]]*\\(.*$", "", requirements)
  packages <- setdiff(unique(c(packages, "posterior", "knitr", "rmarkdown", "torch", "filelock")), c("", "R"))

  lib <- file.path(root, ".Rlibrary")
  dir.create(lib, showWarnings = FALSE)
  lib <- normalizePath(lib, mustWork = TRUE)
  .libPaths(c(lib, .libPaths()))
  Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  available <- function() vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  missing <- packages[!available()]
  if (length(missing)) {
    repos <- getOption("repos")
    if (!length(repos) || identical(unname(repos[1L]), "@CRAN@"))
      repos <- c(CRAN = "https://cloud.r-project.org")
    utils::install.packages(missing, lib = lib, repos = repos, dependencies = NA)
    missing <- packages[!available()]
    if (length(missing)) stop("Install the missing R dependencies: ", paste(missing, collapse = ", "))
  }
  if (!rmarkdown::pandoc_available())
    stop("Install Pandoc for the Chicago HTML report and rerun setup.", call. = FALSE)

  source_id <- list(sha256 = digest::digest(archive, algo = "sha256", file = TRUE),
                    R = as.character(getRversion()), platform = R.version$platform)
  stamp <- file.path(lib, "chicago-package.rds")
  if (!torch::torch_is_installed()) torch::install_torch()
  installed <- file.path(lib, "bdynets")
  same <- file.exists(stamp) && identical(readRDS(stamp), source_id) &&
    file.exists(file.path(installed, "DESCRIPTION"))
  if (!same) {
    status <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL",
                      shQuote(paste0("--library=", lib)), shQuote(archive)))
    if (status != 0L) stop("R CMD INSTALL failed for the bundled bdynets source.", call. = FALSE)
  }
  ns <- loadNamespace("bdynets", lib.loc = lib)
  stopifnot(identical(normalizePath(getNamespaceInfo(ns, "path")), normalizePath(installed)),
            all(c("lags", "lag_counts") %in% names(formals(ns$gls_fit_general))),
            isTRUE(ns$gls_control("quick")$hybrid_sampler),
            exists(".gls_hybrid", envir = ns, inherits = FALSE))
  if (!same) {
    tmp <- tempfile(tmpdir = lib)
    on.exit(unlink(tmp), add = TRUE)
    saveRDS(source_id, tmp)
    stopifnot(file.rename(tmp, stamp))
  }
  message(if (same) "Verified existing " else "Installed ", "bdynets ",
          description[1L, "Version"], " in ", lib, "\nSource SHA256: ", source_id$sha256,
          "\nPandoc: ", rmarkdown::pandoc_version())
}
entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
setup_chicago(dirname(normalizePath(gsub("~+~", " ", entry, fixed = TRUE))))
