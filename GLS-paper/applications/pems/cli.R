# Shared Study 1-style CLI. Both arms read the same immutable panel.
pems_arm_cli <- function(arm, entry, args) {
  arm <- match.arg(arm,c("gls","competitors"))
  opt <- list(action="plan",profile="full",cores="1",seed="20260904",
              `results-dir`="~/bdynets-results")
  if (arm=="gls") opt$model <- "both"
  keys <- sub("^--([^=]+)=.*$","\\1",args)
  if (any(!grepl("^--[a-z-]+=.+$",args)) || anyDuplicated(keys) || any(!keys %in% names(opt)))
    stop("Use unique --name=value options from ",paste(names(opt),collapse=", "))
  opt[keys] <- as.list(sub("^--[^=]+=","",args))
  if (!opt$action %in% c("data","plan","run","report")) stop("Unknown --action.")
  positive <- function(x) {
    if (!grepl("^[1-9][0-9]*$",x) || as.numeric(x)>.Machine$integer.max)
      stop("Cores and seed must be positive integers.")
    as.integer(x)
  }
  cores <- positive(opt$cores)
  seed <- positive(opt$seed)
  parent <- path.expand(opt[["results-dir"]])
  if (!grepl("^(/|[A-Za-z]:[/\\\\])",parent)) stop("--results-dir needs an absolute parent.")
  here <- file.path(dirname(dirname(entry)),"applications","pems")
  source(file.path(here,"../results.R"),local=TRUE)
  scripts <- file.path(here,"workstation","scripts")
  source(file.path(here,"data.R"),local=TRUE)
  # The extended pilot changes only MCMC effort. Keep the detector subset,
  # predictive draw budget and all competitor schedules at their pilot values.
  extended <- opt$profile=="pilot-long"
  schedule <- if (extended) "pilot" else opt$profile
  clean <- opt$profile=="clean"
  if (clean) {
    source(file.path(here,"clean.R"),local=TRUE)
    schedule <- "full"
  }
  cfg <- pems_profile(schedule)
  if (extended) {
    cfg$iterations <- 15000L
    cfg$burn <- 5000L
  }
  # Chain count is a fit setting. Shared panel and benchmark files stay unchanged.
  chains <- if (schedule=="full") 10L else if (extended) 8L else 3L
  workers <- min(cores,chains)
  gls <- c("adaptive_gls","gls")
  competitors <- c("pnar","sa_pgss","gwn","stgcn")
  jobs <- if (arm=="gls") gls else competitors
  if (arm=="gls" && opt$model!="both") {
    if (!opt$model %in% gls) stop("Choose --model=both, gls or adaptive_gls.")
    jobs <- opt$model
  }
  out <- file.path(parent,"pems")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  out <- normalizePath(out,winslash="/",mustWork=TRUE)
  datafile <- file.path(out,"data.rds")
  archive <- file.path(here,"workstation","pems-orange-county-workdays.zip")
  fingerprint <- function(paths) {
    h <- unname(tools::md5sum(paths))
    if (anyNA(h)) stop("Missing source or output file.")
    h
  }
  lock <- function(name) {
    handle <- filelock::lock(file.path(out,paste0(".",name,".lock")),timeout=10000)
    if (is.null(handle)) stop("Busy PeMS job: ",name)
    handle
  }
  publish <- function(value,path) {
    tmp <- tempfile(tmpdir=dirname(path))
    on.exit(unlink(tmp))
    saveRDS(value,tmp)
    if (!file.rename(tmp,path)) stop("Failed to publish ",path)
  }
  prepare <- function() {
    handle <- lock("data")
    on.exit(filelock::unlock(handle))
    identity <- list(profile=opt$profile,seed=seed,source=fingerprint(c(archive,file.path(here,"data.R"))))
    if (clean) identity$screen <- fingerprint(file.path(here,"clean.R"))
    if (!file.exists(datafile)) {
      if (opt$action=="report") stop("Generate PeMS data before reporting.")
      d <- pems_data(archive,cfg)
      if (clean) {
        d <- pems_clean(d)
        cfg$sites <- which(d$audit$retained)
        cfg$cells <- length(cfg$sites)*length(d$workday$split$test)
        write.csv(d$audit,file.path(out,"detector-audit.csv"),row.names=FALSE)
        write.csv(d$zero_runs,file.path(out,"zero-runs.csv"),row.names=FALSE)
      }
      publish(c(d,list(config=cfg,identity=identity,seed=seed)),datafile)
    }
    panel <- readRDS(datafile)
    if (!identical(panel$identity,identity)) stop("Profile, seed or data changed. Use a separate --results-dir.")
    panel
  }
  panel <- prepare()
  cfg <- panel$config
  cat("PeMS",opt$profile,"in",out,"\n",length(cfg$sites),"detectors, 8/3/3 workdays,",
      cfg$cells,"valid test cells.\n")
  if (opt$action=="data") return(invisible(out))
  if (opt$action=="report") {
    source(file.path(here,"report.R"),local=TRUE)
    pems_report(out,panel,c(gls,competitors))
    return(invisible(out))
  }
  if (arm=="gls") {
    cat("GLS lags 1 and 480. Adaptive GLS partially pools calendar slopes and shares one slope on the\n",
        "log1p of the mean at the same slot over five preceding workdays.\n",
        "Count model:", bdynets:::.gls_launcher_model(), "selection", bdynets:::.gls_launcher_selection(), "\n",
        chains,"chains x",cfg$iterations,"iterations,",cfg$burn,"warmup per chain,",
        chains*(cfg$iterations-cfg$burn),"retained per model,",cfg$draws,
        "predictive draws, seed",seed,"with up to",workers,"chain workers.\n")
  } else {
    cat("Standard PNAR(1), PNAR(2), sa-PGSS, Graph WaveNet and STGCN.\n",
        "No added history predictor. Neural jobs use CUDA when available, otherwise CPU.\n",
        "CPU budget of",cores,"with up to",min(cores,4L),"threads per neural job.\n")
  }
  for (job in jobs) cat(job, if (file.exists(file.path(job_path(out,job),"complete.rds"))) "saved" else "pending","\n")
  if (opt$action=="plan") return(invisible(out))

  Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",
             VECLIB_MAXIMUM_THREADS="1",
             R_LIBS=paste(.libPaths(),collapse=.Platform$path.sep))
  rscript <- file.path(R.home("bin"),if (.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  call <- function(exe,argv) {
    status <- system2(exe,shQuote(as.character(argv)))
    if (status!=0L) stop("Command failed with status ",status,": ",argv[1])
  }
  step <- function(file,...) call(rscript,c("--vanilla",file,...))
  if (arm=="gls") {
    if (!requireNamespace("bdynets",quietly=TRUE) ||
        !"lag_counts" %in% names(formals(bdynets::gls_fit_general)) ||
        !all(c("factor_shift","local_scale_transport") %in% names(bdynets::gls_control())) ||
        !exists(".count_roll",asNamespace("bdynets"),inherits=FALSE) ||
        !requireNamespace("posterior",quietly=TRUE))
      stop("Install the checkout's main bdynets package and posterior. See GLS-paper/setup_environment.R.")
    pkg <- find.package("bdynets")
    files <- c(file.path(here,"gls",c("model.R","baseline.R")),file.path(pkg,"R/bdynets.rdb"),
               list.files(file.path(pkg,"libs"),"[.](dll|so|dylib)$",recursive=TRUE,full.names=TRUE))
  } else {
    opt$profile <- schedule
    source(file.path(here,"competitors.R"),local=TRUE)
    files <- c(file.path(here,"competitors.R"), file.path(here,"../neural.R"),
               file.path(scripts,c("run_sa_pgss.R","run_pems_sa_pgss.R")),
               file.path(here,"../../../bdynets/R/rolling-neural-models.R"))
  }
  run_job <- function(job) {
    handle <- lock(job)
    on.exit(filelock::unlock(handle))
    dest <- job_path(out,job)
    dir.create(dest,recursive=TRUE,showWarnings=FALSE)
    identity <- list(job=job,hash=fingerprint(c(datafile,files,file.path(scripts,"evaluation.R"))))
    if (arm=="gls") {
      identity$chains <- chains
      identity$backend <- "cpp"
      identity$count_model <- bdynets:::.gls_launcher_model()
      identity$selection <- bdynets:::.gls_launcher_selection()
    }
    manifest <- file.path(dest,"manifest.rds")
    if (!file.exists(manifest)) publish(identity,manifest)
    if (!identical(readRDS(manifest),identity)) stop("Inputs or engine changed for ",job,". Choose a new results directory.")
    done <- file.path(dest,"complete.rds")
    paths <- file.path(dest,c("predictions.csv",if (arm=="gls") c("fit.rds","diagnostics.csv"),
                              if (job=="adaptive_gls") "acceptance.csv"))
    if (file.exists(done)) {
      if (!identical(readRDS(done),fingerprint(paths))) stop("Corrupt output for ",job)
      message("Verified saved ",job)
      return()
    }
    if (arm=="gls") step(file.path(here,"gls/model.R"),out,job,workers,here,chains) else
      pems_competitor(job, panel, out, scripts, cores, opt, step)
    publish(fingerprint(paths),done)
  }
  for (job in jobs) run_job(job)
  if (arm=="competitors") {
    source(file.path(scripts,"evaluation.R"),local=TRUE)
    frames <- do.call(rbind,lapply(jobs,function(id)
      read.csv(file.path(job_path(out,id),"predictions.csv"))))
    scores <- score_frames(frames[frames$period=="test",])
    publish_scores(out, data.frame(model=scores$Method,cells=scores$Cells,
      RMSE=scores$RMSE,MAE=scores$MAE,NLPD=-scores$Log_score,coverage95=scores$Coverage95))
  }
  invisible(out)
}
