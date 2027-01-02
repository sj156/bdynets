# Reuse the offline cache builder without changing the previous launcher's
# version pin or checkpoint signatures. Keep the compiled library on local disk.
engine_version <- "0.3.0.9025"
engine_hash <- "62abf23877702738e5e5d4ef9ac20c340ee5ef4f4435756f99cab7029488e70f"

file_sha <- function(path) digest::digest(file = path, algo = "sha256")
hash_object <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2)
check_archive <- function(root) {
  archive <- file.path(root, "engine", paste0("bdynets-", engine_version, ".tar.gz"))
  if (!file.exists(archive) || !identical(file_sha(archive), engine_hash))
    stop("Missing or altered bdynets source bundle: ", archive)
  archive
}

load_engine <- function(root, output) {
  archive <- check_archive(root)
  builder <- new.env(parent = baseenv())
  # The shared builder uses library(), utils, and standard R helpers.
  sys.source(file.path(root, "..", "four-models", "setup.R"), envir = builder)
  tmp <- tempfile("two-discounts-")
  stopifnot(dir.create(tmp))
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  utils::untar(archive, exdir = tmp, tar = "internal")
  src <- file.path(tmp, "bdynets")
  desc <- read.dcf(file.path(src, "DESCRIPTION"))
  stopifnot(desc[1, "Package"] == "bdynets", desc[1, "Version"] == engine_version)
  packages <- builder$.study_dependencies(desc)
  versions <- vapply(packages, function(p) as.character(utils::packageVersion(p)), "")
  key <- list(source = builder$.study_tree_hash(src), archive = engine_hash,
              platform = R.version$platform, R = R.version.string, arch = .Platform$r_arch,
              dependencies = versions)
  parent <- file.path(output, "_library")
  dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  cache <- file.path(normalizePath(parent, mustWork = TRUE), hash_object(key))
  lock <- filelock::lock(paste0(cache, ".lock"), timeout = Inf)
  if (is.null(lock)) stop("Cannot lock the build directory")
  on.exit(filelock::unlock(lock), add = TRUE)
  if ("bdynets" %in% loadedNamespaces())
    stop("Use a fresh Rscript --vanilla session for this study.")
  if (!builder$.study_cache_valid(cache, key)) {
    message("Building bdynets ", engine_version, " in ", parent)
    builder$.study_install(src, cache, key, desc)
    if (!builder$.study_cache_valid(cache, key)) stop("Failed to verify compiled package")
  }
  .libPaths(c(cache, .libPaths()))
  loadNamespace("bdynets", lib.loc = cache)
  expected <- file.path(cache, "bdynets")
  native <- normalizePath(getLoadedDLLs()[["bdynets"]][["path"]], mustWork = TRUE)
  stopifnot(identical(normalizePath(getNamespaceInfo("bdynets", "path")), expected),
            identical(as.character(utils::packageVersion("bdynets")), engine_version),
            startsWith(native, file.path(expected, "libs", "")))
  message("Verified bdynets ", engine_version, " and native library")
  invisible(key)
}
