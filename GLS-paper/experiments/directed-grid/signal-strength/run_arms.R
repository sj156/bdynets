# Independent arms on frozen Section 5.1 panels.
study_fun <- function(name) getFromNamespace(paste0(".gls_study_", name), "bdynets")
save_result <- function(value, path) {
  dir.create(dirname(path), recursive=TRUE, showWarnings=FALSE)
  bdynets::bdynets_atomic_write(path, function(tmp) saveRDS(value,tmp))
}

read_signal_panel <- function(folder, seed, profile="full") {
  index <- read.csv(file.path(folder,"input_manifest.csv"), stringsAsFactors=FALSE)
  files <- file.path(folder,index$path)
  stopifnot(length(files)>0L, !anyDuplicated(index$path),
    identical(unname(tools::md5sum(files)),index$md5))
  saved <- readRDS(file.path(folder,"inputs","panels.rds"))
  stopifnot(identical(saved$control$seed,as.integer(seed)),
    identical(saved$profile,profile))
  expected_test <- bdynets::rolling_half_split(saved$control$n_total)$test
  if (!all(vapply(saved$views, function(v) identical(v$split$test, expected_test), logical(1))))
    stop("Frozen signal inputs use an earlier test split. Generate revised inputs in a fresh directory.")
  saved
}

prepare_signal_panel <- function(folder, seed, profile="full") {
  if (file.exists(file.path(folder,"input_manifest.csv"))) {
    read_signal_panel(folder,seed,profile)
    return(invisible(NULL))
  }
  if (dir.exists(file.path(folder,"inputs")))
    stop("Partial signal inputs exist without a committed manifest. Preserve them and use a fresh folder.")
  cfg <- bdynets::gls_study_control(profile,seed=as.integer(seed))
  if (profile=="full" && !identical(cfg$signal_grid,c(0,0.10,0.15)))
    stop("Reinstall bdynets from this checkout to use the manuscript signal grid 0, 0.10, 0.15.")
  split <- bdynets::rolling_half_split(cfg$n_total)
  cfg$train_fraction <- length(split$train) / cfg$n_total
  cfg$validation_fraction <- length(split$validation) / cfg$n_total
  design <- bdynets::gls_study_design(cfg)
  stopifnot(isTRUE(all.equal(study_fun("split")(cfg), split)))
  Q <- study_fun("fourier_design")(cfg$n_total,cfg$season_period,cfg$fitted_fourier_order)
  views <- lapply(cfg$signal_grid, function(q)
    list(simulation=bdynets::gls_simulate_grid(q,design,cfg),split=split,covariates=Q))
  stage <- tempfile("signal-inputs-",tmpdir=folder)
  dir.create(stage); on.exit(unlink(stage,recursive=TRUE))
  dir.create(file.path(stage,"inputs"))
  saveRDS(list(control=cfg,design=design,views=views,profile=profile),
    file.path(stage,"inputs","panels.rds"))
  study_fun("export_benchmark_data")(views,design$graph,cfg,stage)
  for (name in c("inputs","benchmark_data")) {
    dest <- file.path(folder,name)
    if (dir.exists(dest) || !file.rename(file.path(stage,name),dest))
      stop("Could not publish signal input directory ",dest)
  }
  files <- c("inputs/panels.rds",file.path("benchmark_data",
    list.files(file.path(folder,"benchmark_data"))))
  manifest <- data.frame(path=files,md5=unname(tools::md5sum(file.path(folder,files))))
  bdynets::bdynets_atomic_write(file.path(folder,"input_manifest.csv"),
    function(tmp) write.csv(manifest,tmp,row.names=FALSE))
}

signal_fit_control <- function(saved) {
  cfg <- saved$control
  cfg$selection <- bdynets:::.gls_launcher_selection()
  cfg["nb_size_prior"] <- list(bdynets:::.gls_launcher_prior())
  cfg$dss_weight <- "fisher"
  cfg$backend <- "cpp"
  # Frozen panels retain their DGP and seed, but full fits use the current
  # sampling budget even when those panels were generated before the change.
  if (identical(saved$profile, "full")) {
    cfg$n_chains <- 4L; cfg$n_iter <- 15000L; cfg$burn_mcmc <- 5000L; cfg$thin <- 1L
  }
  cfg
}

fit_signal_gls <- function(folder, saved, fit_model = bdynets::gls_fit_study, criterion = "mean_neg_log_prob",
                           input_file = file.path(folder,"inputs","panels.rds"),
                           arm_directory = function(signal) file.path(folder,sprintf("signal_%.2f",signal))) {
  cfg <- signal_fit_control(saved)
  limit <- as.integer(Sys.getenv("GLS_GRID_WORKERS_PER_RUN",unset=as.character(cfg$n_chains)))
  cfg$parallel_chains <- .Platform$OS.type != "windows" && limit >= cfg$n_chains
  # The same frozen DGP is fitted with the requested physical prior.
  design <- saved$design
  design$affinity_features <- study_fun("make_graph_laplace_feature")(
    design$graph,design$pairs,cfg$graph_laplace_rho0,cfg$affinity_feature_tolerance)
  design$control <- cfg
  performance <- vector("list",length(saved$views))
  scenarios <- vector("list",length(saved$views))
  checksum <- unname(tools::md5sum(input_file))
  for (i in seq_along(saved$views)) {
    view <- saved$views[[i]]; sim <- view$simulation; split <- view$split
    dir <- arm_directory(sim$signal)
    dir.create(dir,showWarnings=FALSE)
    identity <- list(control=cfg,input_md5=checksum,affinity_features=design$affinity_features,
      package_version=as.character(utils::packageVersion("bdynets")))
    settings <- file.path(dir,"arm_settings.rds")
    if(file.exists(settings)) stopifnot(identical(readRDS(settings),identity)) else save_result(identity,settings)
    result <- file.path(dir,"gls_arm.rds")
    if(file.exists(result)) {
      scenario <- readRDS(result)
    }
    if (!file.exists(result) || (cfg$selection == "dss" && !identical(scenario$dss$criterion, criterion))) {
      fitfile <- file.path(dir,"fit.rds")
      if(file.exists(fitfile)) fit <- readRDS(fitfile) else {
        fit <- fit_model(sim,design,cfg,
          draw_dir=file.path(dir,"draws"),chunk_size=100L)
        save_result(fit,fitfile)
      }
      dss <- if (cfg$selection == "dss") bdynets::gls_dss(fit,split$validation,cfg,criterion = criterion)
      full <- predict(fit,split$test,split$validation,rep(1,nrow(design$pairs)),label="GLS",control=cfg)
      sparse <- if (!is.null(dss)) predict(fit,split$test,split$validation,dss$d,label="GLSS",control=cfg)
      scenario <- list(simulation=sim,X=fit$X,covariates=fit$covariates,fit=fit,
        screen=bdynets::gls_screen(fit),dss=dss,split=split,convergence=bdynets::gls_diagnostics(fit),
        predictions=list(full=full,dss=sparse))
      save_result(scenario,result)
    }
    observed <- scenario$simulation$Y[split$test, , drop = FALSE]
    models <- c(full = "GLS", if (!is.null(scenario$dss)) c(dss = "GLSS"))
    performance[[i]] <- do.call(rbind, lapply(names(models), function(key) {
      pred <- scenario$predictions[[key]]
      f <- bdynets::gls_count_mixture_forecast(pred$lambda, observed, nb_size=pred$nb_size, seed = cfg$seed)
      data.frame(signal = sim$signal, Model = unname(models[key]),
                 as.list(bdynets::score_count_forecast(observed, f)))
    }))
    scenario$performance <- performance[[i]]
    scenarios[[i]] <- scenario
  }
  dir.create(file.path(folder,"tables"),showWarnings=FALSE)
  bdynets::bdynets_atomic_write(file.path(folder,"tables","gls_performance.csv"),
    function(tmp) write.csv(do.call(rbind,performance),tmp,row.names=FALSE))
  diagnostic_rows <- lapply(scenarios,function(s) {
    d <- s$convergence; d$signal <- s$simulation$signal; d
  })
  path_rows <- lapply(scenarios,function(s) {
    d <- if (cfg$selection == "dss") s$dss$table else s$screen; d$signal <- s$simulation$signal; d
  })
  for (name in c("MCMC_convergence",if (cfg$selection == "dss") "DSS_path" else "amplitude-screen")) {
    rows <- if(name=="MCMC_convergence") diagnostic_rows else path_rows
    bdynets::bdynets_atomic_write(file.path(folder,"tables",paste0(name,".csv")),
      function(tmp) write.csv(do.call(rbind,rows),tmp,row.names=FALSE))
  }
  save_result(structure(list(control=cfg,design=design,scenarios=scenarios),
    class=c("gls_grid_study","list")),file.path(folder,"GLS_simulation_summary.rds"))
}

fit_signal_pnar <- function(folder,saved) {
  scores <- lapply(saved$views,function(view) {
    sim <- view$simulation; split <- view$split; cfg <- saved$control
    X <- study_fun("standardize_from_train")(sim$X_raw,split$train)$X
    do.call(rbind,lapply(1:2,function(order) {
      fit <- study_fun("fit_pnar")(sim$Y,X,view$covariates,split$train,saved$design$graph$W,order)
      pred <- study_fun("predict_pnar")(fit,split$test,cfg)
      data.frame(signal = sim$signal, Model = sprintf("PNAR(%d), physical W",order),
        as.list(bdynets::poisson_forecast_metrics(sim$Y[split$test,,drop=FALSE], pred$mean)))
    }))
  })
  dir.create(file.path(folder,"tables"),showWarnings=FALSE)
  bdynets::bdynets_atomic_write(file.path(folder,"tables","pnar_performance.csv"),
    function(tmp) write.csv(do.call(rbind,scores),tmp,row.names=FALSE))
}

collect_signal_arms <- function(folder) {
  files <- file.path(folder,"tables",c("gls_performance.csv","pnar_performance.csv"))
  tabs <- lapply(files,read.csv)
  stopifnot(!anyDuplicated(do.call(rbind,tabs)[c("signal","Model")]))
  bdynets::bdynets_atomic_write(file.path(folder,"tables","predictive_performance.csv"),
    function(tmp) write.csv(do.call(rbind,tabs),tmp,row.names=FALSE))
}

if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  if(length(args)!=3L || !args[1L] %in% c("data","gls","pnar","collect"))
    stop("Rscript run_arms.R <data|gls|pnar|collect> <folder> <seed>")
  folder <- args[2L]; seed <- as.integer(args[3L])
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  if(args[1L]=="data") {
    tryCatch(prepare_signal_panel(folder,seed),error=function(e) {
      if(conditionMessage(e)!="Unstable GLS simulation DGP; reduce the signal or baseline.") stop(e)
      message(conditionMessage(e)); quit(status=42L)
    })
  } else {
    saved <- read_signal_panel(folder,seed)
    switch(args[1L],gls=fit_signal_gls(folder,saved),pnar=fit_signal_pnar(folder,saved),
      collect=collect_signal_arms(folder))
  }
}

