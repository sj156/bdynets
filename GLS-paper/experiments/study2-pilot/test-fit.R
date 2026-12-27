# Exercise real study kernels with all 576 pairs. Stop mid-chunk during both
# warmup and sampling, then compare all restored fields with uninterrupted runs.
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)))
scripts <- normalizePath(file.path(dirname(here), "directed-grid", "paired-panel", "scripts"))
for (file in c("design.R", "fit.R", "run.R")) source(file.path(here, file))
input <- pilot_panels(1L, scripts)$partial
ns <- asNamespace("bdynets")
p <- input$pairs
self <- p$target == p$source
f <- pilot_features(input, TRUE)
flat <- pilot_features(input, FALSE)
stopifnot(identical(f[self, 1], flat[self, 1]), sd(flat[!self, 1]) == 0,
          sd(f[!self, 1]) > 0, abs(mean(flat)) < 1e-12)
plan <- pilot_plan("pilot", 1:10, pilot_cases, pilot_models$model)
seeds <- unlist(lapply(seq_len(nrow(plan)), function(i) {
  row <- plan[i, ]
  cfg <- pilot_control("pilot", row$replicate, row$case_id, row$model)
  stopifnot(cfg$n_iter == 15000L, cfg$burn_mcmc == 5000L, cfg$n_chains == 4L,
    identical(identical(cfg$local_scale_mode, "independent"), row$model %in% c("M3", "M4")))
  vapply(1:4, function(id) bdynets::gls_study_seed("MCMC", paste(0.15, id), cfg), 0L)
}))
stopifnot(nrow(plan) == 240L, length(seeds) == 960L, !anyDuplicated(seeds))
tr <- input$split$train
x <- ns$.gls_study_standardize_from_train(log1p(rbind(input$pre_history, head(input$Y, -1))), tr)$X
y <- input$Y[tr, ]
check <- function(model) {
  cfg <- pilot_control("smoke", 1L, "partial", model)
  adapter <- if (model == "M2") "grid_static_kernel.R" else "study_rank_one.R"
  env <- new.env()
  sys.source(file.path(scripts, adapter), env)
  kernel <- env$grid_study_chain_kernel()
  call <- function(fun, store = NULL)
    fun(y, x[tr, ], input$covariates[tr, ], p, f, colMeans(y), .15, 1L, cfg, store)
  expected <- call(kernel)
  folder <- tempfile()
  dir.create(folder)
  store <- ns$.gls_checkpoint_store(folder, NULL, 5L, 7L, FALSE, list(control = cfg))
  interrupted <- kernel
  hook <- new.env(parent = environment(kernel))
  hook$.gls_study_checkpoint <- function(resume, iteration, names, frame, result = NULL) {
    ns$.gls_study_checkpoint(resume, iteration, names, frame, result)
    stop("test interruption")
  }
  environment(interrupted) <- hook
  for (at in c(7L, 14L)) {
    msg <- tryCatch(call(interrupted, store), error = conditionMessage)
    stopifnot(identical(msg, "test interruption"),
              readRDS(ns$.gls_chain_snapshots(file.path(folder, "chain-0001")))$iteration == at)
    store <- ns$.gls_checkpoint_store(folder, NULL, 5L, 7L, TRUE, list(control = cfg))
  }
  resumed <- call(kernel, store)
  restored <- ns$.gls_read_chain_draws(resumed, store$path, cfg)
  stopifnot(identical(call(kernel, store), resumed),is.null(restored$nb_size)==is.null(cfg$nb_size_prior))
  if (!is.null(cfg$nb_size_prior))
    stopifnot(length(restored$nb_size)==12L,all(restored$nb_size>0),sd(restored$nb_size)>0)
  for (field in names(restored)) {
    if (!identical(restored[[field]], expected[[field]]))
      stop("Resume mismatch in ", model, " for ", field)
  }
  # An altered committed chunk must block retirement and resume.
  file <- file.path(store$path, resumed$draw_chunks$files[1])
  old <- readBin(file, raw(), n = file.size(file))
  writeBin(as.raw(1L), file)
  stopifnot(inherits(try(call(kernel, store), silent = TRUE), "try-error"))
  writeBin(old, file)
  result <- file.path(dirname(folder), paste0(basename(folder), "-result.rds"))
  saveRDS(list(model = model), result)
  retire <- function(dry = FALSE) ns$.gls_study_retire_chunks(folder, result,
    pilot_file_hash(result), list(resumed$draw_chunks), dry_run = dry)
  stopifnot(length(retire(TRUE)) > 0, file.exists(file))
  retire()
  retire()
  stopifnot(!file.exists(file), file.exists(result))
  message("Verified ", model, " restart and chunk retirement.")
}
for (m in c("M2", "M4", "M6")) check(m)
