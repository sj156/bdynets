#!/usr/bin/env Rscript
# Rscript fit_gls.R /path/to/panel.rds dynamic [formal|smoke]
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 2:3)
file_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
here <- dirname(normalizePath(gsub("~+~", " ", file_arg, fixed=TRUE)))
source(file.path(here,"driver-options.R"))
default_scripts <- file.path(here, "..", "directed-grid", "paired-panel", "scripts")
scripts <- normalizePath(Sys.getenv("BDYNETS_GRID_SCRIPTS", default_scripts), winslash="/", mustWork=TRUE)
source(file.path(scripts, "fit_panel.R"))
data_path <- normalizePath(args[1L], winslash="/", mustWork=TRUE)
type <- match.arg(args[2L], c("dynamic", "adaptive"))
formal <- match.arg(if(length(args)==3L) args[3L] else "formal",c("formal","smoke"))=="formal"
sampling <- s4_chain_schedule(if(formal) "full" else "smoke")
folder <- s4_gls_dir(dirname(data_path),if(formal) "methods" else "smoke-methods",type)
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
lock <- filelock::lock(file.path(folder,"fit.lock"),timeout=0L)
if(is.null(lock)) stop("GLS fit directory in use")
input <- readRDS(data_path)
stopifnot(identical(dim(input$Y), c(450L,30L)), identical(dim(input$covariates),c(450L,0L)),
          identical(as.integer(input$split$train),1:300),
          identical(dim(input$pre_history),c(1L,30L)))
pairs <- bdynets::gls_all_pairs(input$graph)
stopifnot(nrow(pairs)==900L, all(input$graph$A == (1-diag(30))))
rep_label <- basename(s4_rep_parent(dirname(data_path)))
rep_id <- if (grepl("^rep-[0-9]{3}$", rep_label)) as.integer(sub("^rep-", "", rep_label)) else NA_integer_
if (formal && (is.na(rep_id) || rep_id < 1L)) stop("Formal panels require a rep-NNN parent directory")
if (is.na(rep_id)) rep_id <- 1L
sampler_seed <- 927114L + (rep_id - 1L) * 1009L
control <- bdynets::gls_study_control("full", backend="cpp", selection=bdynets:::.gls_launcher_selection(), nb_size_prior=bdynets:::.gls_launcher_prior(), dss_weight="fisher",
    seed=sampler_seed, factor_dim=1L, n_total=450L,
  train_fraction=2/3, validation_fraction=1/6, fitted_fourier_order=0L,
  shrinkage_spec="learned_dictionary", graph_laplace_rho0=0.9, n_chains=sampling$n_chains,
  parallel_chains=TRUE, n_iter=sampling$n_iter,
  burn_mcmc=sampling$burn_mcmc, thin=sampling$thin, progress_every=if(formal) 100L else 10L,
  dss_validation_draws=if(formal) 150L else 9L, predictive_draws=if(formal) 600L else 12L,
  dss_max_draws=if(formal) 600L else 12L, dss_n_lambda=if(formal) 100L else 6L,
  dss_predictive_tolerance=.007)
if (type == "adaptive") {
  control$baseline_pooling <- bdynets::gls_study_control("smoke", baseline_pooling="adaptive")$baseline_pooling
}
features <- study_function(".gls_study_make_graph_laplace_feature")(input$graph,pairs,.9)
cross <- pairs$source!=pairs$target
stopifnot(ncol(features)==1L, diff(range(features[cross,1L]))<1e-9,
          min(features[!cross,1L])>max(features[cross,1L]))
adapter <- file.path(scripts, "study_rank_one.R")
id <- list(method=type, panel_md5=unname(tools::md5sum(data_path)), control=control,
           package=as.character(packageVersion("bdynets")), scripts_md5=unname(tools::md5sum(
             c(adapter,file.path(scripts,"fit_panel.R")))))
conf_file <- file.path(folder,"settings.rds")
if(file.exists(conf_file)) stopifnot(identical(id,readRDS(conf_file))) else write_result(id,conf_file)
fit_file <- file.path(folder,"fit.rds")
if(!file.exists(fit_file)) {
  begin <- Sys.time()
  fit <- fit_panel(input,control,features,pairs,folder,adapter)
  fit$input_md5 <- id$panel_md5
  fit$method <- paste0(type,"_physical")
  fit$elapsed_seconds <- as.numeric(difftime(Sys.time(),begin,units="secs"))
  write_result(fit,fit_file)
}
filelock::unlock(lock)
cat("Completed",fit_file,"\n")
