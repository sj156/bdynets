# One mixed panel, four fits. No refits for plotting or reporting.
Sys.setenv(OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1,
           VECLIB_MAXIMUM_THREADS=1, BLIS_NUM_THREADS=1)
file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- dirname(dirname(dirname(normalizePath(gsub("~+~", " ", file, fixed=TRUE)))))
if (file.exists(file.path(root, "library", "pilot-source.rds")))
  .libPaths(c(file.path(root, "library"), .libPaths()))
here <- file.path(root, "GLS-paper", "experiments", "study2-pilot")
scripts <- file.path(dirname(here), "directed-grid", "paired-panel", "scripts")
for (name in c("design", "fit", "run", "metrics")) source(file.path(here, paste0(name, ".R")))
for (name in c("grid_recovery", "study_rank_one", "grid_forecast"))
  source(file.path(scripts, paste0(name, ".R")))
args <- commandArgs(TRUE)
# Preserve the original OUTPUT_DIR [cores] calls for existing demo bundles.
if (length(args) && !startsWith(args[1L], "--")) {
  if (length(args) > 2L) stop("Expected a results directory and optional core budget.")
  args <- c("--action=run", paste0("--results-dir=", args[1L]),
            if (length(args)==2L) paste0("--cores=", args[2L]))
}
keys <- sub("=.*", "", sub("^--", "", args))
opt <- list(action="plan", `results-dir`="~/bdynets-results", cores="4")
if (any(!grepl("^--[a-z-]+=.+$", args)) || anyDuplicated(keys) || any(!keys %in% names(opt)))
  stop("Use --action=data|plan|run|report --results-dir=PATH --cores=4.")
opt[keys] <- as.list(sub("^--[^=]+=", "", args))
if (!opt$action %in% c("data","plan","run","report") ||
    !grepl("^[1-9][0-9]*$", opt$cores) || as.numeric(opt$cores) > .Machine$integer.max)
  stop("Invalid demonstration action or core budget.")
cores <- min(4L, as.integer(opt$cores))
models <- c("M2","M4","M5","M6")
out <- file.path(path.expand(opt[["results-dir"]]), "study2-demo")
if (opt$action == "plan") {
  message("One partial-overlap panel, four fits (M2, M4, M5, M6), up to ", cores,
          " simultaneous chains. Saved summaries: ",
          sum(file.exists(file.path(out,models,"summary.rds"))), "/4. Output: ", out)
  quit(status=0L)
}
if (opt$action == "report" && !all(file.exists(file.path(out,models,"summary.rds"))))
  stop("All four saved summaries are required for reporting. Use --action=run to finish.")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
out <- normalizePath(out)
lock <- filelock::lock(file.path(out,"demo.lock"), timeout=0)
if (is.null(lock)) stop("This example is already running.")
input_file <- file.path(root,"inputs","study2-pilot","panels","partial","rep-001","data.rds")
if (!file.exists(input_file)) input_file <- file.path(out,"data.rds")
if (file.exists(input_file)) {
  saved <- readRDS(input_file)
  stopifnot(identical(saved$hash, pilot_hash(saved$input)))
  input <- saved$input
} else input <- pilot_panels(1L, scripts)$partial
stopifnot(input$metadata$replicate == 1L, input$case_id == "partial")
if (opt$action == "data") {
  if (!file.exists(input_file)) bdynets::bdynets_atomic_write(input_file,
    function(f) saveRDS(list(input=input, hash=pilot_hash(input)), f))
  message("Verified the partial-overlap panel at ", input_file)
  filelock::unlock(lock)
  quit(status=0L)
}
# Reuse the original model and seeds while changing only the compute budget.
standard_control <- pilot_control
pilot_control <- function(profile, replicate, case_id, model) {
  cfg <- standard_control("pilot", replicate, case_id, model)
  cfg$n_iter <- 1000L
  cfg$burn_mcmc <- 500L
  cfg$predictive_draws <- 80L
  cfg
}
runtime <- pilot_runtime(here, scripts)
active <- which(input$truth_type %in% c("persistent", "dynamic", "both"))
inactive <- which(input$truth_type == "inactive")
cross <- sort(c(active, inactive))
truth <- input$truth_theta[,input$split$train,drop=FALSE]
rmse <- function(x) sqrt(mean(x^2))
score <- function(fit) {
  est <- grid_training_estimate(fit, ncol(truth))
  # With no DSS tuning, validation observations only update the rolling state.
  ids <- pilot_interval_ids(fit$chain_id, fit$control$predictive_draws)
  forecast <- grid_predictor(fit, scripts, globalenv(), ids, 23711L)
  rate <- forecast(rep(1, nrow(input$pairs)))
  prediction <- apply(rate, c(1,2), mean)[length(input$split$validation) +
                                           seq_along(input$split$test), , drop=FALSE]
  error <- est$theta - truth
  change <- est$theta - rowMeans(est$theta)
  changing <- input$truth_type %in% c("both","dynamic")
  net <- matrix(fit$network_rms, ncol=4L)
  metrics <- data.frame(model=fit$pilot_model, active_RMSE=rmse(error[active,]),
    inactive_RMSE=rmse(error[inactive,]),
    active_AP=pilot_average_precision(cross %in% active, est$amplitude[cross]),
    dynamic_AP=pilot_average_precision(changing[active], sqrt(rowMeans(change[active,]^2))),
    test_MAE=mean(abs(prediction - input$Y[input$split$test,])),
    network_Rhat=posterior::rhat(net), network_ESS=posterior::ess_bulk(net))
  list(metrics=metrics, theta=est$theta[active,], prediction=prediction)
}
demo_fit <- function(model) {
  folder <- file.path(out,model)
  cp <- file.path(folder,"checkpoints")
  path <- file.path(folder,"summary.rds")
  id <- list(panel=pilot_hash(input), runtime=runtime, model=model,
             cfg=pilot_control("pilot",1L,"partial",model), score=pilot_hash(body(score)))
  fresh <- !file.exists(path)
  if (fresh && opt$action == "report") stop("Missing summary for ", model)
  if (fresh) {
    message("Fitting ",model)
    dir.create(cp,recursive=TRUE,showWarnings=FALSE)
    pilot_guard(folder,16)
    fit <- pilot_fit(input, model, "pilot", scripts, cp, id, cores, 250L, 16L)
    value <- c(list(identity=id,indices=lapply(fit$chains,`[[`,"draw_chunks")),score(fit))
    if (model == "M2") value$metrics$dynamic_AP <- NA_real_
    bdynets::bdynets_atomic_write(path, function(x) saveRDS(list(value=value,hash=pilot_hash(value)),x))
  }
  check <- readRDS(path)
  stopifnot(identical(check$hash,pilot_hash(check$value)), identical(check$value$identity,id),
            all(is.finite(check$value$theta)),all(is.finite(check$value$prediction)))
  if (fresh) stopifnot(identical(check$value,value))
  if (opt$action == "run") getFromNamespace(".gls_study_retire_chunks","bdynets")(cp,path,pilot_file_hash(path),check$value$indices)
  # A static model has no dynamic ranking. Avoid ranking floating-point
  # differences between a constant and its numerically computed mean.
  answer <- check$value
  if (model == "M2") answer$metrics$dynamic_AP <- NA_real_
  print(answer$metrics)
  answer
}
res <- setNames(lapply(models,demo_fit),models)
scores <- do.call(rbind,lapply(res,`[[`,"metrics"))
paths <- data.frame(pair=rep(input$pairs$pair[active],each=ncol(truth)),
                    type=rep(input$truth_type[active],each=ncol(truth)),
                    time=rep(seq_len(ncol(truth)),length(active)),
                    truth=as.vector(t(truth[active,])))
for (model in models) paths[[model]] <- as.vector(t(res[[model]]$theta))
write.csv(scores,file.path(out,"scores.csv"),row.names=FALSE)
write.csv(paths,file.path(out,"paths.csv"),row.names=FALSE)
source(file.path(here,"demo-figure.R"))
demo_figure(paths,file.path(out,"trajectories.pdf"))
filelock::unlock(lock)
