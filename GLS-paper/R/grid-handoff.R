# A transfer row identifies one posterior. GLS and its DSS projection share it.
grid_roster <- function() {
  do.call(rbind, lapply(c("signal","paired"), function(study) {
    expand.grid(replicate=seq_len(10L), study=study, case=s2_cases(study),
                method=s2_methods("gls",study,TRUE), stringsAsFactors=FALSE,
                KEEP.OUT.ATTRS=FALSE)
  }))
}

grid_config <- function(paper, root, adaptive) {
  entry <- file.path(paper,"tools","study2-gls.R")
  cfg <- s2_options("gls",entry,c("--action=run","--profile=full",
    paste0("--model=",if (adaptive) "adaptive" else "vanilla"),
    paste0("--data-root=",file.path(root,"study2-data")),
    paste0("--output=",file.path(root,"study2-gls"))))
  cfg$family <- TRUE
  cfg
}

check_grid_posterior <- function(path) {
  fit <- readRDS(path)
  cfg <- fit$control
  if (!identical(cfg$baseline_pooling,"adaptive") ||
      (!is.null(cfg$seasonal_pooling) && !identical(cfg$seasonal_pooling,"hierarchical")) || cfg$n_iter!=15000L ||
      cfg$burn_mcmc!=5000L || cfg$thin!=1L || cfg$n_chains!=4L ||
      !identical(vapply(fit$chains, function(ch) as.integer(ch$chain_id), integer(1)),1:4) ||
      !all(vapply(fit$chains, function(ch) {
        idx <- ch$draw_chunks
        isTRUE(idx$n_saved==10000L && idx$last_iteration==15000L &&
               sum(idx$sizes)==10000L && length(idx$files)==length(idx$hashes))
      },logical(1)))) stop("Unexpected adaptive posterior schedule or incomplete chain: ",path)
  if (ncol(fit$covariates)) {
    chunk <- readRDS(file.path(dirname(path),"draws",basename(fit$draw_store$path),
                              fit$chains[[1L]]$draw_chunks$files[1L]))
    if (!identical(ncol(chunk$draws$baseline_global_scale),1L+ncol(fit$covariates)))
      stop("Expected hierarchical calendar draws: ",path)
  }
  invisible(fit)
}

# A split-layout signal worker commits the forecasts of each strength before
# committing its three-strength summary. Re-score those completed strengths
# directly, even if the worker was interrupted during a later strength.
saved_signal_scores <- function(folder, id, meta, panel, replicate) {
  path <- file.path(folder,id)
  arm <- readRDS(file.path(path,"gls_arm.rds"))
  dss <- bdynets:::.gls_launcher_selection()=="dss"
  settings <- readRDS(file.path(path,"arm_settings.rds"))
  fit <- check_grid_posterior(file.path(path,"fit.rds"))
  signal <- as.numeric(sub("^signal_","",id))
  index <- which(vapply(panel$views,function(v) v$simulation$signal==signal,logical(1)))
  stopifnot(length(index)==1L,identical(arm$simulation,panel$views[[index]]$simulation),
            identical(arm$split,panel$views[[index]]$split),
            identical(fit$control,settings$control), identical(fit$control$seed,meta$seed),
            identical(fit$control$baseline_pooling,"adaptive"),fit$control$n_chains==4L,
            fit$control$n_iter==15000L,fit$control$burn_mcmc==5000L,fit$control$thin==1L,
            if (dss) identical(arm$dss$criterion,"mean_neg_log_prob") else
              is.null(arm$dss) && !is.null(arm$screen),
            identical(fit,arm$fit))
  observed <- arm$simulation$Y[arm$split$test,,drop=FALSE]
  forecasts <- lapply(arm$predictions[c("full",if (dss) "dss")],function(pred) {
    f <- bdynets::gls_count_mixture_forecast(pred$lambda,observed,nb_size=pred$nb_size,seed=meta$seed)
    s2_forecast_metrics(observed,f)
  })
  data.frame(study="signal",replicate=replicate,seed=meta$seed,case=id,model="adaptive",
             specification="gls",decision=c("continuous",if (dss) "paired_1se"),
             method=c("adaptive_gls",if (dss) "adaptive_glss"),do.call(rbind,forecasts),row.names=NULL)
}

grid_export <- function(paper, source, root) {
  Sys.unsetenv("BDYNETS_FLAT_STUDY_ROOT")
  on.exit(Sys.unsetenv("BDYNETS_FLAT_STUDY_ROOT"))
  vanilla <- grid_config(paper,source,FALSE)
  adaptive <- grid_config(paper,source,TRUE)
  roster <- grid_roster()
  roster$completed <- FALSE
  scores <- list()
  for (study in c("signal","paired")) for (r in 1:10) {
    old <- s2_folder(vanilla$data_root,r,study)
    if (!file.exists(file.path(old,"data.rds")) || readRDS(file.path(old,"data.rds"))$status!="complete")
      stop("Frozen inputs required: ",old)
    meta <- s2_data(vanilla,r,study)
    scores[[length(scores)+1L]] <- s2_family_scores(vanilla,r,study,meta)
    folder <- s2_folder(adaptive$gls_root,r,study)
    input <- file.path(old,"results")
    if (study=="signal") panel <- readRDS(file.path(input,"inputs","panels.rds"))
    for (i in which(roster$study==study & roster$replicate==r)) {
      id <- roster$case[i]
      method <- roster$method[i]
      dest <- s2_method_dir(adaptive,r,folder,id,method)
      record <- file.path(dest,"job.rds")
      if (file.exists(record) && identical(readRDS(record)$status,"complete")) {
        check_grid_posterior(file.path(if (study=="signal") file.path(dest,id) else dest,"fit.rds"))
        rows <- s2_family_scores(adaptive,r,study,meta,id,method)
      } else if (study=="signal" && file.exists(file.path(dest,id,"gls_arm.rds"))) {
        rows <- saved_signal_scores(dest,id,meta,panel,r)
      } else {
        next
      }
      roster$completed[i] <- TRUE
      scores[[length(scores)+1L]] <- rows
    }
    # Publish the original views in the existing one-directory-per-panel layout.
    # This preserves the original redraws and allows dispatch at fit granularity.
    Sys.setenv(BDYNETS_FLAT_STUDY_ROOT=file.path(root,"study2-directed-grid"))
    target <- grid_config(paper,root,TRUE)
    job <- s2_folder(target$data_root,r,study)
    dir.create(job,recursive=TRUE,showWarnings=FALSE)
    meta$hashes <- s2_publish_data(target,r,study,job,input,meta$seed)
    s2_save(meta,file.path(job,"generation.rds"))
    s2_data(target,r,study)
    Sys.unsetenv("BDYNETS_FLAT_STUDY_ROOT")
  }
  write.csv(roster,file.path(root,"study2-roster.csv"),row.names=FALSE)
  write.csv(s2_bind(scores),file.path(root,"study2-saved.csv"),row.names=FALSE)
  message(sum(roster$completed)," saved adaptive fits, ",sum(!roster$completed)," delegated grid fits.")
}

grid_handoff <- function(paper,root,action,cores) {
  Sys.setenv(BDYNETS_FLAT_STUDY_ROOT=file.path(root,"study2-directed-grid"))
  on.exit(Sys.unsetenv("BDYNETS_FLAT_STUDY_ROOT"))
  cfg <- grid_config(paper,root,TRUE)
  cfg$cores <- cores
  cfg$runtime <- s2_runtime(cfg$here)
  cfg$libraries <- .libPaths()
  roster <- read.csv(file.path(root,"study2-roster.csv"))
  expected <- grid_roster()
  stopifnot(identical(roster[names(expected)],expected),is.logical(roster$completed),
            !anyNA(roster$completed))
  saved <- read.csv(file.path(root,"study2-saved.csv"))
  scores <- list(saved)
  ready <- roster$completed
  for (study in cfg$studies) for (r in cfg$reps) {
    inputs <- file.path(s2_folder(cfg$data_root,r,study),"generation.rds")
    if (!file.exists(inputs) || readRDS(inputs)$status!="complete") stop("Missing panel manifest: ",inputs)
    meta <- s2_data(cfg,r,study)
    for (i in which(roster$study==study & roster$replicate==r)) {
      id <- roster$case[i]
      method <- roster$method[i]
      matched <- saved[saved$study==study & saved$replicate==r & saved$case==id &
                       saved$specification==sub("^adaptive_","",method),]
      stopifnot(all(matched$seed==meta$seed),sum(matched$model=="vanilla")==2L,
                sum(matched$model=="adaptive")==2L*roster$completed[i])
      if (roster$completed[i]) next
      dir <- s2_method_dir(cfg,r,NULL,id,method)
      path <- file.path(dir,"job.rds")
      if (!file.exists(path) || readRDS(path)$status!="complete") next
      check_grid_posterior(file.path(dir,"fit.rds"))
      scores[[length(scores)+1L]] <- s2_family_scores(cfg,r,study,meta,id,method)
      ready[i] <- TRUE
    }
  }
  pending <- roster[!ready,,drop=FALSE]
  cap <- s2_capacity(cfg,nrow(pending))
  message("Study 2: ",sum(ready),"/270 complete, ",nrow(pending),
          " pending, up to ",cap$slots," simultaneous four-chain fits.")
  if (action=="plan") return(invisible(NULL))
  if (action=="run" && nrow(pending)) {
    if (cap$per!=4L) stop("Four available cores are required for each grid fit.")
    pending <- pending[order(pending$study!="signal",pending$replicate),]
    s2_schedule(cfg,pending,cap)
    return(grid_handoff(paper,root,"report",cores))
  }
  if (nrow(pending)) stop("Grid results are still incomplete.")
  combined <- s2_bind(scores)
  stopifnot(nrow(combined)==1080L)
  s2_write_family(combined,file.path(root,"study2-directed-grid","reports","gls-family"))
}
