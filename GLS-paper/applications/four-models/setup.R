# Called only for runs that use the bundled bdynets. No downloads or changes
# to the original source tree. Multiple launches can share the output folder.

.study_dependencies <- function(description) {
  fields <- intersect(c("Depends", "Imports", "LinkingTo"), colnames(description))
  terms <- trimws(unlist(strsplit(description[1L, fields], ",", fixed = TRUE)))
  packages <- unique(c(sub("[[:space:]]*\\(.*$", "", terms), "matrixStats", "digest", "filelock"))
  packages <- setdiff(packages, c("", "R"))
  required_r <- grep("^R[[:space:]]*\\(>=", terms, value = TRUE)
  if (length(required_r)) {
    min_version <- sub(".*>=[[:space:]]*([0-9.]+).*", "\\1", required_r[1L])
    if (getRversion() < min_version) stop("The bundled bdynets requires R >= ", min_version)
  }
  missing <- packages[!vapply(packages, function(p) nzchar(system.file(package = p)), TRUE)]
  if (length(missing))
    stop("Missing local R packages for bdynets and scoring: ", paste(missing, collapse = ", "),
         ". Install these dependencies in a library on .libPaths() before running. Setup is offline.",
         call. = FALSE)
  for (p in packages) {
    tryCatch(loadNamespace(p), error = function(e)
      stop("Cannot load required R package ", p, ". ", conditionMessage(e), call. = FALSE))
  }
  invisible(packages)
}

.study_tree_hash <- function(path) {
  files <- sort(list.files(path, all.files = TRUE, recursive = TRUE, no.. = TRUE), method = "radix")
  if (!length(files)) stop("Empty package directory ", path)
  hashes <- vapply(file.path(path, files), function(f)
    digest::digest(f, file = TRUE, algo = "sha256"), "", USE.NAMES = FALSE)
  digest::digest(paste(files, hashes, sep = "\t", collapse = "\n"), algo = "sha256", serialize = FALSE)
}

.study_cache_valid <- function(lib, key) {
  marker <- file.path(lib, "build.rds")
  if (!file.exists(marker)) return(FALSE)
  tryCatch({
    meta <- readRDS(marker)
    identical(meta$key, key) &&
      identical(meta$installed, .study_tree_hash(file.path(lib, "bdynets")))
  }, error = function(e) FALSE)
}

.study_install <- function(src, cache, key, description) {
  parent <- dirname(cache)
  log <- paste0(cache, ".log")
  # Build in a private writable copy. Never leave object files in the bundle.
  tmp <- tempfile("bdynets-src-")
  stage <- tempfile(".bdynets-stage-", tmpdir = parent)
  if (!dir.create(tmp)) stop("Cannot create temporary source folder ", tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  if (!dir.create(stage)) stop("Cannot create temporary library ", stage)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  if (!file.copy(src, tmp, recursive = TRUE, copy.mode = FALSE))
    stop("Could not copy the bundled bdynets package into ", tmp)
  copy <- file.path(tmp, "bdynets")
  if (!identical(.study_tree_hash(copy), key$source))
    stop("The temporary source differs from the checked bundle. Retry with a stable copy.")
  # Pass the parent's R library search path to the installer, including local
  # dependencies configured with .libPaths(). Limit compilation to two jobs.
  cmd <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "R.exe" else "R")
  env <- c("MAKEFLAGS=-j2", paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = .Platform$path.sep))))
  status <- system2(cmd, c("CMD", "INSTALL", "--preclean", "--no-multiarch",
                          shQuote(paste0("--library=", stage)), shQuote(copy)),
                    env = env, stdout = log, stderr = log)
  if (status != 0L) {
    tail <- if (file.exists(log)) utils::tail(readLines(log, warn = FALSE), 12L) else ""
    stop("R CMD INSTALL failed for bundled bdynets. Check the local C++17 toolchain, make ",
         "and R build dependencies. Log at ", log, "\n", paste(tail, collapse = "\n"),
         call. = FALSE)
  }
  pkg <- file.path(stage, "bdynets")
  installed <- read.dcf(file.path(pkg, "DESCRIPTION"))
  if (!all(installed[1L, c("Package", "Version")] == description[1L, c("Package", "Version")]))
    stop("Installed package and bundled source versions differ")
  saveRDS(list(key = key, installed = .study_tree_hash(pkg)), file.path(stage, "build.rds"))
  # Publish only a complete installation. Preserve any pre-existing damaged
  # cache for inspection rather than deleting a user's files.
  if (file.exists(cache)) {
    old <- tempfile(".invalid-bdynets-", tmpdir = parent)
    if (!file.rename(cache, old)) stop("Cannot move incomplete cache ", cache)
    message("Preserved the incomplete library at ", old)
  }
  if (!file.rename(stage, cache)) stop("Cannot publish the completed library at ", cache)
  invisible(cache)
}

ensure_study_library <- function(root, output) {
  # Keep the Chicago 9017 package and its job signatures independent.
  archive <- file.path(root,"engine","bdynets-0.3.0.9022.tar.gz")
  stopifnot(digest::digest(file=archive,algo="sha256")=="a2da3dcc51f310c2a560de3844b0c105c5a6056a95319dbfe055b7b857530cfa")
  staging <- tempfile("study-source-")
  stopifnot(dir.create(staging))
  on.exit(unlink(staging,recursive=TRUE),add=TRUE)
  utils::untar(archive,exdir=staging,tar="internal")
  src <- normalizePath(file.path(staging, "bdynets"), mustWork = TRUE)
  desc <- read.dcf(file.path(src, "DESCRIPTION"))
  if (nrow(desc) != 1L || desc[1L, "Package"] != "bdynets" || desc[1L, "Version"] != "0.3.0.9022")
    stop("Expected bdynets 0.3.0.9022 under the workstation root")
  .study_dependencies(desc)
  key <- list(source = .study_tree_hash(src), version = unname(desc[1L, "Version"]),
              platform = R.version$platform, R = as.character(getRversion()),
              arch = .Platform$r_arch, Rcpp = as.character(utils::packageVersion("Rcpp")))
  hash <- digest::digest(key, algo = "sha256", serializeVersion = 2)
  parent <- file.path(output, "_library")
  if (!dir.exists(parent)) dir.create(parent, showWarnings = FALSE, recursive = TRUE)
  if (!dir.exists(parent)) stop("Cannot create the local study library under ", output)
  parent <- normalizePath(parent, mustWork = TRUE)
  cache <- file.path(parent, paste0(key$version, "-", hash))
  expected <- file.path(cache, "bdynets")
  # Never replace a namespace or native library in a running R session.
  loaded <- "bdynets" %in% loadedNamespaces()
  if (loaded && !identical(normalizePath(getNamespaceInfo("bdynets", "path")), expected))
    stop("Another bdynets installation is already loaded. Start the launcher in a fresh Rscript session.")
  lock <- filelock::lock(paste0(cache, ".lock"), timeout = Inf)
  if (is.null(lock)) stop("Cannot lock the local study library ", cache)
  on.exit(filelock::unlock(lock), add = TRUE)
  if (!.study_cache_valid(cache, key)) {
    if (loaded) stop("The loaded library changed on disk. Restart Rscript to rebuild it safely.")
    message("Building local bdynets ", key$version, " with at most two compilation jobs")
    .study_install(src, cache, key, desc)
    if (!.study_cache_valid(cache, key)) stop("Installed library failed verification at ", cache)
  } else message("Using cached bdynets ", key$version, " at ", cache)
  .libPaths(c(cache, .libPaths()))
  suppressPackageStartupMessages(library("bdynets", lib.loc = cache, character.only = TRUE))
  dll <- getLoadedDLLs()[["bdynets"]][["path"]]
  if (!identical(normalizePath(getNamespaceInfo("bdynets", "path")), expected) ||
      !identical(normalizePath(find.package("bdynets")), expected) ||
      !identical(as.character(utils::packageVersion("bdynets")), key$version) ||
      is.null(dll) || !startsWith(normalizePath(dll), paste0(expected, "/libs/")))
    stop("The bdynets namespace or native DLL is outside the verified library ", cache)
  invisible(cache)
}
