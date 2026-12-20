# The current paper workflows share one build of the checkout. Historical
# workstation archives have their own, deliberately different package sources.
gls_normal_library <- function() {
  paths <- strsplit(Sys.getenv("R_LIBS_USER"), .Platform$path.sep, fixed = TRUE)[[1L]]
  paths <- paths[nzchar(paths) & paths != "NULL"]
  if (length(paths)) path.expand(paths[1L]) else .libPaths()[1L]
}

gls_activate_library <- function(path = NULL, create = FALSE) {
  if (is.null(path)) path <- gls_normal_library()
  if (!length(path) || !nzchar(path)) stop("Empty R library path.")
  if (!dir.exists(path) && create && !dir.create(path, recursive = TRUE, showWarnings = FALSE) &&
      !dir.exists(path)) stop("Cannot create library ", path)
  if (dir.exists(path)) .libPaths(c(path, .libPaths()))
  normalizePath(path, winslash = "/", mustWork = FALSE)
}

gls_files_id <- function(folder, files) {
  hashes <- vapply(file.path(folder, files), function(f)
    unname(digest::digest(file = f, algo = "sha256")), "")
  digest::digest(setNames(hashes, files), algo = "sha256", serializeVersion = 2)
}

# Keep the exact original Divvy scientific identity for completed case records.
gls_source_id <- function(pkg) {
  files <- sort(c("DESCRIPTION", "NAMESPACE",
    list.files(pkg, pattern = "\\.(R|cpp|c|hpp|h)$|Makevars", recursive = TRUE)), method = "radix")
  files <- files[grepl("^(DESCRIPTION|NAMESPACE|R/|src/|inst/include/)", files)]
  gls_files_id(pkg, files)
}

gls_build_id <- function(pkg) {
  # Include auxiliary installed files, without hashing local compiler products.
  aux <- list.files(pkg, recursive = TRUE)
  aux <- sort(aux[grepl("^(inst/|data/|configure|cleanup|src/.*\\.(cc|cxx|f|f90)$)", aux)],
              method = "radix")
  list(schema = 1L, source = gls_source_id(pkg), installed_inputs = gls_files_id(pkg, aux),
       R = as.character(getRversion()), platform = R.version$platform, arch = .Platform$r_arch,
       Rcpp = as.character(utils::packageVersion("Rcpp")))
}

gls_read_stamp <- function(path) {
  if (!file.exists(path)) return(NULL)
  tryCatch(readRDS(path), error = function(e) NULL)
}

gls_installed_id <- function(folder) {
  files <- sort(list.files(folder, recursive = TRUE), method = "radix")
  files <- files[grepl("^(DESCRIPTION$|NAMESPACE$|Meta/package.rds$|R/|libs/|include/|scripts/|python/)", files)]
  if (!all(c("DESCRIPTION","NAMESPACE","Meta/package.rds","R/bdynets.rdb","R/bdynets.rdx") %in% files) ||
      !any(endsWith(files, .Platform$dynlib.ext))) return(NULL)
  gls_files_id(folder, files)
}

gls_build_matches <- function(lib, id) {
  folder <- file.path(lib, "bdynets")
  stamp <- file.path(folder, "Meta", "gls-build.rds")
  if (file.exists(stamp)) {
    saved <- gls_read_stamp(stamp)
    return(is.list(saved) && identical(saved$id, id) && is.character(saved$files) &&
             identical(saved$files, gls_installed_id(folder)))
  }
  # Pre-existing isolated Divvy libraries carry the original source fingerprint.
  if (!identical(gls_read_stamp(file.path(lib, "divvy-source.rds")), id$source)) return(FALSE)
  meta <- gls_read_stamp(file.path(folder, "Meta", "package.rds"))
  is.list(meta) && identical(meta$Built$Platform, id$platform) &&
    identical(as.character(meta$Built$R), id$R) && !is.null(gls_installed_id(folder))
}

gls_checkout_package <- function(pkg, lib, check = FALSE, rebuild = FALSE) {
  if (!requireNamespace("digest", quietly = TRUE) || !requireNamespace("Rcpp", quietly = TRUE))
    stop("Install the checkout dependencies with setup first.", call. = FALSE)
  id <- gls_build_id(pkg)
  folder <- file.path(lib, "bdynets")
  if (!check) {
    # Serialise concurrent setup commands and recheck after acquiring the lock.
    lock <- filelock::lock(file.path(lib, ".bdynets-gls-install.lock"), timeout = 600000)
    if (is.null(lock)) stop("Another setup is using ", lib)
    on.exit(filelock::unlock(lock), add = TRUE)
  }
  matched <- gls_build_matches(lib, id)
  if (check && !matched)
    stop("No verified bdynets build for this checkout and R runtime in ", lib,
         ". Run setup once, or select the matching --library directory.", call. = FALSE)
  loaded <- "bdynets" %in% loadedNamespaces()
  if (loaded && (rebuild || !matched ||
        !identical(normalizePath(getNamespaceInfo("bdynets", "path")), normalizePath(folder))))
    stop("Restart R before replacing or switching the loaded bdynets build.", call. = FALSE)
  if (!matched || rebuild) {
    message("Building bdynets in ", lib)
    # Compile a private copy so another process can use the same source tree.
    tmp <- tempfile("gls-build-")
    stopifnot(dir.create(tmp), file.copy(pkg, tmp, recursive = TRUE))
    copy <- file.path(tmp, "bdynets")
    stopifnot(identical(id, gls_build_id(copy)))
    old <- Sys.getenv("R_LIBS", unset = NA_character_)
    on.exit(if (is.na(old)) Sys.unsetenv("R_LIBS") else Sys.setenv(R_LIBS = old), add = TRUE)
    Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
    exe <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "R.exe" else "R")
    status <- system2(exe, c("CMD", "INSTALL", "--preclean", "--clean", "--no-multiarch",
                             shQuote(paste0("--library=", lib)), shQuote(copy)))
    if (status != 0L) stop("bdynets source installation failed.", call. = FALSE)
    if (!identical(id, gls_build_id(pkg))) stop("Sources changed during installation. Run setup again.")
    files <- gls_installed_id(folder)
    if (is.null(files)) stop("Incomplete installed package in ", lib)
    path <- file.path(folder, "Meta", "gls-build.rds")
    temp <- tempfile(tmpdir = dirname(path))
    saveRDS(list(id = id, files = files), temp, version = 2)
    stopifnot(file.rename(temp, path), gls_build_matches(lib, id))
  } else message("Reusing verified bdynets in ", lib)
  ns <- loadNamespace("bdynets", lib.loc = lib)
  stopifnot(identical(normalizePath(getNamespaceInfo(ns, "path")), normalizePath(folder)))
  invisible(folder)
}
