# Rscript --vanilla GLS-paper/experiments/study2-pilot/test-collect.R
# Two synthetic return trees exercise collection without invoking a fit.
path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
here <- dirname(normalizePath(gsub("~+~", " ", path, fixed = TRUE)))
tool <- file.path(dirname(dirname(here)), "tools", "study2-pilot-collect.R")
lib <- file.path(dirname(dirname(dirname(here))), "library")
if (file.exists(file.path(lib, "pilot-source.rds"))) .libPaths(c(lib, .libPaths()))
scripts <- file.path(dirname(here), "directed-grid", "paired-panel", "scripts")
for (file in c("fit.R", "run.R")) source(file.path(here, file))
source(tool)
runtime <- pilot_runtime(here, scripts)
foreign <- runtime
foreign$R <- "different R release"
foreign$platform <- "other-platform"
foreign$code[length(foreign$code)] <- pilot_hash("different platform binary")
tmp <- tempfile("return-trees-")
roots <- file.path(tmp, c("one", "two"))
data <- file.path(tmp, "data")
out <- file.path(tmp, "reports")
args <- c(paste0("--root=", roots), paste0("--data-root=", data),
          "--profile=smoke", paste0("--output=", out))
panel <- list(case_id = "partial", metadata = list(replicate = 1L),
              pairs = expand.grid(target = 1:24, source = 1:24))
panel$truth_type <- with(panel$pairs, ifelse(source == target, "self", "inactive"))
saved <- list(input = panel, hash = pilot_hash(panel),
              design = runtime$code[c("design.R", "generate_grid.R")])
path <- file.path(data, "study2-pilot", "panels", "partial", "rep-001", "data.rds")
dir.create(dirname(path), recursive = TRUE)
saveRDS(saved, path)
fixture <- function(host, model, rt, status = "complete", hash = saved$hash) {
  row <- pilot_plan("smoke", 1L, "partial", model)
  config <- list(profile = "smoke", runtime = rt, every = 7L, retention = "compact")
  id <- pilot_id(config, row, hash)
  parent <- file.path(roots[host], "study2-pilot", "smoke", "partial", "rep-001", model)
  dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  job <- list(identity = id, status = status)
  if (status == "complete") {
    result <- c(id, list(configuration = pilot_control("smoke", 1L, "partial", model),
      metrics = data.frame(count_MAE = as.numeric(sub("M", "", model)), intensity_RMSE = 1,
        trajectory_RMSE_active = 1, trajectory_RMSE_inactive = 1, active_AP = 0.5, dss_F1 = 0.5),
      links = subset(data.frame(panel$pairs, truth_type = panel$truth_type), source != target),
      chains = data.frame(chain = as.character(1:4), retained = 12L),
      indices = as.list(1:4), diagnostics = data.frame(Converged = TRUE)))
    file <- file.path(parent, "result.rds")
    saveRDS(result, file)
    job$hash <- pilot_file_hash(file)
  } else job$error <- "test failure"
  saveRDS(job, file.path(parent, "job.rds"))
  parent
}
reject <- function(pattern) {
  msg <- tryCatch({pilot_merge(args, here); ""}, error = conditionMessage)
  if (!grepl(pattern, msg, fixed = TRUE)) stop("Expected ", pattern, ", received ", msg)
}
a <- fixture(1L, "M4", runtime)
b <- fixture(2L, "M6", foreign)
f <- fixture(2L, "M2", foreign, "failed")
files <- list.files(c(roots, data), recursive = TRUE, full.names = TRUE)
hashes <- tools::md5sum(files)
exit <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(tool), shQuote(args)))
stopifnot(exit == 0L, identical(hashes, tools::md5sum(files)))
read <- function(name) read.csv(file.path(out, paste0(name, ".csv")))
hosts <- read("runtimes")
s <- subset(read("paired_summary"), model == "M6" & reference == "M4" &
            case_id == "partial" & metric == "count_MAE")
jobs <- read("jobs")
stopifnot(nrow(s) == 1L, s$mean == 2, s$completed == 1L, is.na(s$se),
          nrow(hosts) == 2L, !anyDuplicated(hosts$installed_hash), !anyDuplicated(hosts$platform),
          nrow(jobs) == 24L, sum(jobs$status == "failed") == 1L,
          sum(jobs$status == "pending") == 21L, nrow(read("links_by_replicate")) == 1104L)
saveRDS(modifyList(saved, list(hash = "broken")), path)
reject("mismatched pilot input")
saveRDS(saved, path)
saveRDS(NULL, file.path(b, "result.rds"))
reject("checksum mismatch")
b <- fixture(2L, "M6", foreign, hash = "wrong panel")
reject("Incompatible run identity")
for (field in c("source_hash", "code", "packages", "rng")) {
  bad <- foreign
  bad[[field]][1] <- "altered"
  b <- fixture(2L, "M6", bad)
  reject("RNG mismatch")
}
b <- fixture(2L, "M6", foreign)
duplicate <- fixture(2L, "M4", foreign)
reject("Overlapping job")
message("Cross-host collection fixtures passed.")
