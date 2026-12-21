# Run from any directory with Rscript. See README.md for the terminal workflow.
entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
home_dir <- dirname(normalizePath(gsub("~+~", " ", entry, fixed = TRUE)))
args <- commandArgs(TRUE)
flag <- function(name, default) {
  key <- paste0("--", name, "=")
  value <- args[startsWith(args, key)]
  if (length(value) > 1) stop("Repeated option: ", name)
  if (length(value)) substring(value, nchar(key) + 1L) else default
}
action <- match.arg(flag("action", "plan"),
  c("plan","data","setup","smoke","run","competitors","score","figure"))
cores <- as.integer(flag("cores","4"))
stopifnot(length(cores) == 1L, !is.na(cores), cores >= 1L, cores <= 24L)
results <- normalizePath(flag("results-dir", file.path(home_dir,"results")), mustWork = FALSE)
dir.create(results, recursive = TRUE, showWarnings = FALSE)
results <- normalizePath(results)
setwd(home_dir)
local_lib <- file.path(home_dir, "library")
if (dir.exists(local_lib)) {
  # PSOCK workers must resolve the same multilag engine at process startup.
  Sys.setenv(R_LIBS = paste(unique(c(local_lib, .libPaths())),
                            collapse = .Platform$path.sep))
}
Sys.setenv(PEMS_RESULTS_DIR = results, PEMS_CORES = cores, OPENBLAS_NUM_THREADS = "1",
           MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
r <- file.path(R.home("bin"), "Rscript")
job <- function(exe, arguments) {
  status <- system2(exe, shQuote(arguments))
  if (status != 0) stop("Command failed (", status, "): ", paste(arguments, collapse = " "))
}
step <- function(name, ...) job(r, c("--vanilla",file.path("scripts",name),...))
full <- file.path(results,"workday_lag1_480_grid8_n20000_b15000")
bench <- file.path(results,"benchmarks")
if (action == "plan") {
  cat("184 detectors; 1,344 retained 15-minute records; 8/3/3 workdays.\n",
      "GLS: three chains of 20,000 iterations including 15,000 burn-in.\n",
      "GLSS: path, 876 singleton and 876 deletion candidates, two joint candidates.\n",
      "Output:",results,"\n")
} else if (action == "data") {
  utils::unzip("pems-orange-county-workdays.zip",exdir = "data")
  x <- readRDS("data/workday-input.rds")
  stopifnot(identical(dim(x$Y),c(1344L,184L)), all(lengths(x$split) == c(768,288,288)),
            sum(x$quality_mask[x$split$test,]) == 51544L, nrow(x$pairs) == 438L,
            all(x$time_steps == 1L))
  for (n in c(1L,480L)) {
    t <- seq.int(n + 1L, nrow(x$Y))
    mask <- x$quality_mask[t-n,,drop=FALSE]
    stopifnot(all(x[[paste0("lag",n,"_counts")]][t,,drop=FALSE][mask] == x$Y_raw[t-n,,drop=FALSE][mask]))
  }
  cat("Verified the June panel, common mask, split and both retained-record lags.\n")
} else if (action == "setup") {
  lib <- file.path(home_dir,"library")
  dir.create(lib, showWarnings = FALSE)
  .libPaths(c(lib,.libPaths()))
  deps <- c("BayesLogit","digest","filelock","curl","data.table","ggplot2","jsonlite",
            "magrittr","Rcpp","posterior")
  missing <- deps[!vapply(deps,requireNamespace,logical(1),quietly=TRUE)]
  if (length(missing)) install.packages(missing, lib=lib, repos="https://cloud.r-project.org")
  job(file.path(R.home("bin"),"R"), c("CMD","INSTALL",paste0("--library=",lib),"bdynets-source.tar.gz"))
} else if (action == "figure") {
  dest <- file.path(results,"reference-figure")
  dir.create(dest,showWarnings=FALSE)
  stopifnot(file.copy("reference/pems-five-measures.csv",dest,overwrite=TRUE))
  step("figure.R",dest)
} else if (action == "smoke") {
  step("run.R","smoke")
} else if (action == "run") {
  step("run.R")
  step("edgewise.R","resume",as.character(cores))
  step("finalize.R",full)
  step("rank_diagnostics.R",full)
} else if (action == "competitors") {
  input <- "data/benchmark-input.rds"
  step("run_pems_sa_pgss.R",input,"scripts/run_sa_pgss.R",file.path(bench,"sa_pgss"),as.character(cores))
  source("../../neural.R")
  source("../../../../bdynets/R/rolling-neural-models.R")
  panel <- readRDS(input)
  dest <- file.path(bench,"gwn")
  mu <- pems_network(panel,"gwn",dest,"full",cores)
  colnames(mu) <- panel$series_labels
  write.csv(data.frame(row=panel$split$test,mu,check.names=FALSE),
            gzfile(file.path(dest,"test_rates.csv.gz"),"wt"),row.names=FALSE)
} else if (action == "score") {
  step("score.R","posterior")
  step("score.R","sa")
  step("score.R","report")
  step("figure.R",file.path(full,"paper_figure"))
}
