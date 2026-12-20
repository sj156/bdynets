# Standalone bundle entry point. The bundled library is private to this copy.
machine_main <- function(args) {
  path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  tools <- dirname(normalizePath(gsub("~+~", " ", path, fixed = TRUE)))
  root <- dirname(dirname(tools))
  here <- file.path(root, "GLS-paper", "experiments", "study2-pilot")
  scripts <- file.path(dirname(here), "directed-grid", "paired-panel", "scripts")
  source(file.path(here, "run.R"), local = TRUE)
  lib <- file.path(root, "library")
  dir.create(lib, showWarnings = FALSE)
  .libPaths(c(lib, .libPaths()))
  Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  if (getRversion() < "4.1") stop("R 4.1 or newer is required.")
  setup <- "--action=setup" %in% args
  if (setup && any(!args %in% c("--action=setup", "--install-deps=yes")))
    stop("Setup accepts only --install-deps=yes")
  deps <- read.dcf(file.path(root, "bdynets", "DESCRIPTION"))[1L, "Imports"]
  deps <- c(trimws(strsplit(deps, ",")[[1L]]), "ps")
  missing <- setdiff(deps, rownames(installed.packages()))
  if (length(missing) && setup && "--install-deps=yes" %in% args) {
    install.packages(missing, lib = lib, repos = "https://cloud.r-project.org")
    missing <- setdiff(deps, rownames(installed.packages()))
  }
  if (length(missing)) stop("Install these R packages or run --action=setup --install-deps=yes: ",
                            paste(missing, collapse = ", "))
  manifest <- file.path(root, "SHA256.csv")
  if (file.exists(manifest)) {
    files <- read.csv(manifest)
    hashes <- vapply(file.path(root, files$file), pilot_file_hash, "", USE.NAMES = FALSE)
    if (!identical(hashes, files$sha256)) stop("Bundle checksum mismatch.")
  }
  source_id <- pilot_source_hash(here, scripts)
  marker <- file.path(lib, "pilot-source.rds")
  if (setup && !file.exists(marker)) {
    exe <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "R.exe" else "R")
    status <- system2(exe, c("CMD", "INSTALL", "--preclean", "--clean", "-l",
                             shQuote(lib), shQuote(file.path(root, "bdynets"))))
    if (status != 0L) stop("Installation failed. Check R build tools and C++17 support.")
    saveRDS(source_id, marker)
  }
  if (!file.exists(marker) || !identical(readRDS(marker), source_id) ||
      !file.exists(file.path(lib, "bdynets", "DESCRIPTION")))
    stop("Use --action=setup in a fresh copy of this bundle.")
  if (setup) {
    message("Verified installation at ", find.package("bdynets"), "\nPilot source ", source_id)
    return(invisible(NULL))
  }
  source(file.path(tools, "study2-pilot.R"), local = globalenv())
}
machine_main(commandArgs(TRUE))
