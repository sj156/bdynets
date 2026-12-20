# Assemble a portable source and data folder. No draws, caches, or installed
# packages are copied. Run the tool from the source checkout.
args <- commandArgs(TRUE)
value <- function(name) {
  key <- paste0("--", name, "=")
  x <- substring(args[startsWith(args, key)], nchar(key) + 1L)
  stopifnot(length(x) == 1L, nzchar(x))
  path.expand(x)
}
stopifnot(length(args) == 2L)
data <- normalizePath(value("data-root"))
target <- value("bundle")
if (file.exists(target) || !dir.create(target, recursive = TRUE)) stop("Use a new --bundle folder.")
target <- normalizePath(target)
entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- dirname(dirname(dirname(normalizePath(gsub("~+~", " ", entry, fixed = TRUE)))))
setwd(root)
here <- "GLS-paper/experiments/study2-pilot"
scripts <- "GLS-paper/experiments/directed-grid/paired-panel/scripts"
source(file.path(here, "run.R"))
source(file.path(here, "fit.R"))
copy <- function(paths, from = root, to = target) {
  for (file in paths) {
    out <- file.path(to, file)
    dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
    if (!file.copy(file.path(from, file), out) ||
        !identical(pilot_file_hash(out), pilot_file_hash(file.path(from, file))))
      stop("Copy failed for ", file)
  }
}
copy(c("bdynets/DESCRIPTION", "bdynets/NAMESPACE", "bdynets/LICENSE",
  list.files(file.path("bdynets", c("R", "src", "inst", "man")), recursive = TRUE,
    full.names = TRUE, pattern = "[.](R|h|hpp|c|cpp|Rd|py|md)$|^Makevars([.]win)?$|^LICENSE$"),
  list.files(here, pattern = "[.](R|Rmd|md)$", full.names = TRUE),
  file.path(scripts, c("generate_grid.R", "grid_forecast.R", "grid_recovery.R",
    "grid_static_kernel.R", "rolling_grid.c", "score_grid.R", "select_dss.R", "study_rank_one.R")),
  file.path("GLS-paper/experiments/study2", c("io.R", "metrics.R")),
  "GLS-paper/tools/study2-demo.R",
  file.path("GLS-paper/tools", paste0("study2-pilot", c("", "-machine", "-collect"), ".R"))))
stopifnot(file.copy(file.path(here, "README.md"), file.path(target, "README.md")))
plan <- pilot_plan("pilot", 1:10, pilot_cases, pilot_models$model)
config <- list(data = file.path(data, "study2-pilot/panels"),
  design = c(design.R = pilot_file_hash(file.path(here, "design.R")),
             generate_grid.R = pilot_file_hash(file.path(scripts, "generate_grid.R"))))
for (i in which(!duplicated(plan[c("case_id", "replicate")]))) {
  row <- plan[i, ]
  pilot_input(config, row)
  copy(file.path("study2-pilot/panels", row$case_id, sprintf("rep-%03d", row$replicate),
                 "data.rds"), data, file.path(target, "inputs"))
}
write.csv(plan, file.path(target, "plan.csv"), row.names = FALSE)
packages <- c("bdynets", "BayesLogit", "posterior", "Rcpp", "ps", "digest", "filelock")
write.csv(data.frame(package = packages, version = vapply(packages,
  function(p) as.character(packageVersion(p)), "")), file.path(target, "versions.csv"),
  row.names = FALSE)
files <- list.files(target, recursive = TRUE)
write.csv(data.frame(file = files, sha256 = vapply(file.path(target, files), pilot_file_hash, "")),
          file.path(target, "SHA256.csv"), row.names = FALSE)
message("Verified ", length(files), " files, including all 40 frozen panels. Bundle: ", target)
