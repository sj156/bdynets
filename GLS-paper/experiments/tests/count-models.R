# Check launch settings without sourcing drivers, generating data or fitting models.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
paper <- dirname(dirname(dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))))
drivers <- c("experiments/methods.R", "experiments/study1-map.R",
  "experiments/04-sign-reversal/fit_gls.R", "experiments/study2-pilot/fit.R",
  "experiments/directed-grid/paired-panel/scripts/fit_grid.R",
  "experiments/directed-grid/signal-strength/run.R",
  "applications/chicago-crime/gls/model.R", "applications/pems/gls/model.R",
  "applications/divvy/gls/design.R", "applications/divvy/workstation/glss.R",
  "applications/divvy/workstation/24h/glss.R")

# Extract just the two model arguments. The rest of each call can depend on data.
model_args <- function(expr) {
  if (!is.call(expr)) return(list())
  args <- as.list(expr)
  keys <- c("backend", "selection", "nb_size_prior", "dss_weight")
  if (all(keys %in% names(args))) return(list(args[keys]))
  do.call(c, lapply(args, model_args))
}
settings <- lapply(drivers, function(path) {
  found <- do.call(c, lapply(parse(file.path(paper, path)), model_args))
  if (length(found) != 1L) stop("Expected one model configuration in ", path)
  found[[1L]]
})
for (expr in parse(file.path(paper, "experiments/directed-grid/signal-strength/run_arms.R"))) {
  if (is.call(expr) && identical(expr[[1]], quote(`<-`)) &&
      identical(expr[[2]], quote(signal_fit_control))) eval(expr)
}

check_models <- function(rule) {
  old <- Sys.getenv("GLS_COUNT_MODEL", unset = NA_character_)
  on.exit(if (is.na(old)) Sys.unsetenv("GLS_COUNT_MODEL") else Sys.setenv(GLS_COUNT_MODEL = old))
  frozen <- bdynets::gls_study_control("smoke", backend = "R", nb_size_prior = c(median = 200, log_sd = 1.5))
  for (choice in c(NA_character_, "kowal", "epinow2", "poisson")) {
    if (is.na(choice)) Sys.unsetenv("GLS_COUNT_MODEL") else Sys.setenv(GLS_COUNT_MODEL = choice)
    model <- if (is.na(choice)) "kowal" else choice
    prior <- if (model != "poisson") model
    stopifnot(identical(bdynets:::.gls_launcher_model(), model))
    check <- function(cfg) {
      stopifnot(identical(cfg$selection, rule), identical(cfg$backend, "cpp"), identical(cfg$nb_size_prior, prior), identical(cfg$dss_weight, "fisher"))
    }
    for (args in settings) {
      opts <- c(list(profile = "smoke"), lapply(args, eval))
      check(do.call(bdynets::gls_control, opts))
      check(do.call(bdynets::gls_study_control, opts))
    }
    check(signal_fit_control(list(profile = "smoke", control = frozen)))
    stopifnot(is.null(bdynets::gls_control("smoke")$nb_size_prior),
              identical(bdynets::gls_study_control("smoke")$nb_size_prior, "kowal"))
  }
  Sys.setenv(GLS_COUNT_MODEL = "unknown")
  stopifnot(inherits(try(bdynets:::.gls_launcher_prior(), silent = TRUE), "try-error"))
}
Sys.unsetenv("GLS_SELECTION")
check_models("amplitude")
Sys.setenv(GLS_SELECTION = "dss")
check_models("dss")
Sys.setenv(GLS_SELECTION = "unknown")
stopifnot(inherits(try(bdynets:::.gls_launcher_selection(), silent = TRUE), "try-error"))
message("Count model configuration checks passed.")
