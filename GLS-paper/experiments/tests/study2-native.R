# Native Study 2 orchestration checks; no formal study is launched.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script <- normalizePath(gsub("~+~", " ", script, fixed = TRUE))
root <- dirname(dirname(dirname(script)))
here <- file.path(root, "experiments", "study2")
for (name in c("metrics.R", "cli.R", "io.R", "data.R", "schedule.R", "report.R", "signal-fit.R", "competitors.R"))
  sys.source(file.path(here, name), envir = globalenv())
entry <- file.path(root, "tools", "study2-gls.R")
cfg <- s2_options("gls", entry, character())
tasks <- s2_tasks(cfg)
stopifnot(nrow(tasks) == 20L, sum(tasks$cases) == 110L, sum(tasks$jobs) == 270L)
other <- s2_options("competitors", entry, character())
stopifnot(sum(s2_tasks(other)$jobs) == 770L, identical(cfg$data_root, other$data_root),
          cfg$output != other$output, !dir.exists(file.path(tempdir(), "uncreated-plan")))
for (study in c("signal", "paired")) stopifnot(setequal(s2_methods("competitors", study),
  c("pooled-pnar", "pnar1", "pnar2", "sa-pgss", "stgcn", "graph-wavenet", "lasso")))
for (cores in c(1L, 2L, 3L, 4L, 5L, 7L, 12L)) {
  cfg$cores <- cores; cap <- s2_capacity(cfg, nrow(tasks))
  stopifnot(cap$per == min(4L, cap$budget),
            cap$slots * cap$per <= cores, cap$slots * cap$per <= cap$detected)
}
plan <- paste(capture.output(s2_plan(cfg, tasks, cap)), collapse = "\n")
stopifnot(grepl("4 chains, 15000 iterations, 5000 warm-up, thin=1", plan, fixed = TRUE),
          grepl("10000 retained draws per chain", plan, fixed = TRUE))
smoke <- s2_options("gls", entry, c("--profile=smoke", "--study=signal"))
stopifnot(s2_capacity(smoke, 1L)$per == 1L)
smoke$studies <- "paired"; smoke_cap <- s2_capacity(smoke, 1L)
stopifnot(smoke_cap$per == min(3L, smoke_cap$budget))
cfg$action <- "data"
stopifnot(s2_capacity(cfg, nrow(tasks))$per == 1L, s2_capacity(other, nrow(tasks))$per == 1L)
# Full profiles and their scientific sensitivities retain 10,000 draws per chain.
full <- bdynets::gls_study_control("full")
stopifnot(full$n_chains == 4L, full$n_iter == 15000L, full$burn_mcmc == 5000L,
          full$thin == 1L, (full$n_iter - full$burn_mcmc) / full$thin == 10000L)
for (preset in c("graph_laplace_tau0025", "graph_laplace_tau0001")) {
  fixed <- bdynets::gls_study_control("full", sensitivity = preset)
  stopifnot(identical(fixed[c("n_chains", "n_iter", "burn_mcmc", "thin")],
                      full[c("n_chains", "n_iter", "burn_mcmc", "thin")]))
  for (profile in c("quick", "smoke")) {
    historical <- bdynets::gls_study_control(profile, sensitivity = preset)
    stopifnot(historical$n_iter == 4000L, historical$burn_mcmc == 2500L)
  }
}
quick <- bdynets::gls_study_control("quick")
smoke_control <- bdynets::gls_study_control("smoke")
stopifnot(quick$n_chains == 3L, quick$n_iter == 300L, quick$burn_mcmc == 150L,
          smoke_control$n_chains == 1L, smoke_control$n_iter == 14L, smoke_control$burn_mcmc == 7L)
# Reusing frozen full inputs must not silently restore the old MCMC budget.
signal_code <- new.env(parent = globalenv())
sys.source(file.path(root, "experiments", "directed-grid", "signal-strength", "run_arms.R"),
           envir = signal_code)
split_dir <- tempfile("study2-half-"); dir.create(split_dir)
signal_code$prepare_signal_panel(split_dir, 20261011L, "smoke")
smoke_panel <- signal_code$read_signal_panel(split_dir, 20261011L, "smoke")
stopifnot(identical(smoke_panel$views[[1L]]$split$test, 22:42))
paired_code <- new.env(parent = globalenv())
sys.source(file.path(root, "experiments", "directed-grid", "paired-panel", "scripts", "generate_grid.R"),
           envir = paired_code)
stopifnot(identical(paired_code$split_grid, list(train = 1:720, validation = 721:900, test = 901:1800)))
full["nb_size_prior"] <- smoke_control["nb_size_prior"] <- list(bdynets:::.gls_launcher_prior())
full$selection <- smoke_control$selection <- bdynets:::.gls_launcher_selection()
old <- full; old$n_chains <- 3L; old$n_iter <- 5000L; old$burn_mcmc <- 4000L
stopifnot(identical(signal_code$signal_fit_control(list(profile = "full", control = old)), full),
          identical(signal_code$signal_fit_control(list(profile = "smoke", control = smoke_control)), smoke_control))
bad <- function(expr) inherits(tryCatch({force(expr); NULL}, error = identity), "error")
stopifnot(bad(s2_options("gls", entry, "--arm=both")), bad(s2_options("gls", entry, "--cores=0")),
          bad(s2_options("gls", entry, "--replicate=51")))
# Result hashes and settings must be checked before reuse.
tmp <- tempfile("study2-tests-"); dir.create(tmp)
cache <- file.path(tmp, "cache")
write <- function() { saveRDS(3, file.path(cache, "value.rds")); 3 }
stopifnot(s2_stage(cache, list(seed = 1L), write) == 3,
          s2_stage(cache, list(seed = 1L), function() stop("must reuse")) == 3,
          bad(s2_stage(cache, list(seed = 2L), write)))
saveRDS(4, file.path(cache, "value.rds"))
stopifnot(bad(s2_stage(cache, list(seed = 1L), write)))
# Report denominators are replicates, and undefined metrics remain visible.
x <- data.frame(case = "a", method = "m", group = "cross", value = c(2, 4, NA))
tab <- s2_summary(x, c("case", "method", "group"), "value")
stopifnot(tab$paired_n == 3, tab$finite_n == 2, tab$nonfinite_n == 1, tab$mean == 3,
          isTRUE(all.equal(tab$MCSE, 1)))
# A complete synthetic study tests report joins; it is confined to tempdir().
cfg <- s2_options("gls", entry, c("--replicate=1:2", paste0("--output=", file.path(tmp, "gls")),
  paste0("--data-root=", file.path(tmp, "data")), paste0("--competitors-root=", file.path(tmp, "competitors"))))
cfg$output <- file.path(tmp, "report")
for (rep in cfg$reps) for (study in cfg$studies) {
  meta <- list(hashes = c(fake = "synthetic"), seed = rep, status = "complete",
    identity = list(profile = "full", split_design = "rolling-half"), history = list(list(seed = rep, status = "complete")))
  s2_save(meta, file.path(s2_folder(cfg$data_root, rep, study), "data.rds"))
  for (group in c("gls", "competitors")) {
    cases <- s2_cases(study)
    methods <- c(s2_methods(group, study), if (group == "gls" && study == "signal" && bdynets:::.gls_launcher_selection()=="dss") "glss")
    values <- expand.grid(case = cases, method = methods, stringsAsFactors = FALSE)
    base <- values$method == if (study == "signal") "gls" else "dynamic_physical"
    values$test_deviance <- rep + ifelse(base, 0, 1)
    for (metric in c(s2_primary_metrics, "intensity_RMSE")) values[[metric]] <- values$test_deviance
    s2_save(list(status = "complete", scores = values, data = meta),
      file.path(s2_folder(cfg[[paste0(group, "_root")]], rep, study), "worker.rds"))
  }
}
s2_report(cfg)
paired <- read.csv(file.path(cfg$output, "paired_summary.csv"))
stopifnot(setequal(paired$metric, s2_primary_metrics), all(paired$paired_n == 2L), all(paired$mean == 1), all(paired$MCSE == 0))
unlink(file.path(s2_folder(cfg$competitors_root, 2L, "signal"), "worker.rds"))
stopifnot(bad(s2_report(cfg)))
# Training-only standardization and lag inputs must ignore test responses.
sys.source(file.path(root, "experiments", "01-graph-error", "neural-training.R"), envir = globalenv())
set.seed(82)
panel <- list(Y = matrix(rpois(50 * 3, 7), 50, 3), covariates = matrix(numeric(), 50, 0),
              split = list(train = 1:30, validation = 31:40, test = 41:50))
before <- study1_neural_samples(panel)
panel$Y[41:50, ] <- panel$Y[41:50, ] + 1000
after <- study1_neural_samples(panel)
stopifnot(identical(before$center, after$center), identical(before$scale, after$scale),
          identical(before$x[before$split$test[1L], , , ], after$x[after$split$test[1L], , , ]))
# Same actual chain kernel, seeds and retained draws with one or two PSOCK workers.
cfg <- bdynets::gls_study_control("smoke", seed = 20261011L, n_chains = 3L)
design <- bdynets::gls_study_design(cfg)
design$affinity_features <- getFromNamespace(".gls_study_make_graph_laplace_feature", "bdynets")(
  design$graph, design$pairs, cfg$graph_laplace_rho0, cfg$affinity_feature_tolerance)
sim <- bdynets::gls_simulate_grid(.1, design, cfg)
results <- list()
for (study in c("signal", "paired")) stopifnot(setequal(s2_methods("competitors", study),
  c("pooled-pnar", "pnar1", "pnar2", "sa-pgss", "stgcn", "graph-wavenet", "lasso")))
for (cores in 1:2) {
  out <- file.path(tmp, paste0("chain-", cores)); dir.create(out)
  Sys.setenv(GLS_GRID_WORKERS_PER_RUN = as.character(cores))
  results[[cores]] <- bdynets::gls_load_draws(s2_signal_fit(sim, design, cfg, file.path(out, "draws"), 10L))
}
for (name in c("alpha", "theta_bar", "L", "beta_path", "network_rms", "tau", "chi", "discount"))
  stopifnot(identical(results[[1L]][[name]], results[[2L]][[name]]))
unlink(tmp, recursive = TRUE)
cat("Study 2 native tests passed: task counts, CPU caps, cache guards, paired joins, no target leakage, exact chain reproducibility.\n")
