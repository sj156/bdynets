# Replay stored fits for MAE, count RMSE, 90% coverage and interval width.
# Rscript --vanilla score_four_metrics.R PANEL_DIR OUTPUT.rds [GRID_SCRIPTS]
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 2:3)
file_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
here <- dirname(normalizePath(gsub("~+~", " ", file_arg, fixed=TRUE)))
scripts <- if (length(args)==3L) args[3] else
  file.path(here, "..", "directed-grid", "paired-panel", "scripts")
scripts <- normalizePath(scripts, mustWork=TRUE)
for (name in c("fit_panel.R","grid_recovery.R","grid_forecast.R","select_dss.R"))
  sys.source(file.path(scripts,name), envir=environment())
source(file.path(here, "predictive_intervals.R"))
source(file.path(here, "..", "..", "..", "bdynets", "R", "forecast-metrics.R"))
folder <- normalizePath(args[1], mustWork=TRUE)
source(file.path(here,"driver-options.R"))
source(file.path(dirname(here),"results-layout.R"))
if (file.exists(file.path(folder,"data.rds")) && grepl("^rep-[0-9]+$",basename(folder)))
  Sys.setenv(BDYNETS_FLAT_STUDY_ROOT=dirname(dirname(folder)))
output <- args[2]
dir.create(dirname(output), recursive=TRUE, showWarnings=FALSE)
lock <- filelock::lock(paste0(output, ".lock"), timeout=0)
if (is.null(lock)) stop("Another process is scoring this panel")
p <- readRDS(file.path(folder,s4_data_name()))
test <- p$split$test
stopifnot(identical(as.integer(test),376:450))
y <- unname(p$Y[test,,drop=FALSE])
rep_id <- as.integer(sub("^rep-","",basename(s4_rep_parent(folder))))
manifest <- read.csv(file.path(s4_rep_parent(folder),"panels.csv"))
rho <- manifest$rho[manifest$case==s4_case_id(folder)]
stopifnot(length(rho)==1L)
panel_hash <- digest::digest(file=file.path(folder,s4_data_name()),algo="sha256")
stopifnot(panel_hash==manifest$panel_sha256[manifest$case==s4_case_id(folder)])
methods <- c("GLS",if (bdynets:::.gls_launcher_selection()=="dss") "GLSS","poisson-lasso","graph-wavenet","pnar-1","pnar-2","sa-pgss")
old_scores <- read.csv(file.path(s4_rep_parent(folder),"paper-evaluation","forecasts.csv"))
old_scores <- old_scores[old_scores$rho==rho,]
gls_dir <- s4_gls_dir(folder,"methods")
saved <- readRDS(file.path(gls_dir,"scored.rds"))
compact <- readRDS(file.path(gls_dir,"fit.rds"))
stopifnot(saved$panel_md5==unname(tools::md5sum(file.path(folder,s4_data_name()))),
          identical(saved$panel_md5,compact$input_md5))
identity <- list(panel_sha256=panel_hash, fit_md5=unname(tools::md5sum(file.path(gls_dir,"fit.rds"))),
  scored_md5=unname(tools::md5sum(file.path(gls_dir,"scored.rds"))),
  forecast_md5=unname(tools::md5sum(file.path(s4_methods(folder),
    methods[!methods %in% c("GLS","GLSS")],"test-mean.csv"))),
  sa_fit_md5=unname(tools::md5sum(file.path(s4_methods(folder),"sa-pgss","fit.rds"))),
  code_md5=unname(layout_legacy_ids(tools::md5sum(c(file.path(here,"score_four_metrics.R"),
    file.path(here,"predictive_intervals.R"),file.path(scripts,
    c("grid_forecast.R","fit_panel.R","select_dss.R")))),dirname(here))),
  level=.90, gwn_intervals="unavailable")
if(file.exists(output)) {
  old <- readRDS(output)
  if(identical(old$identity,identity)) {
    cat("Using",output,"\n")
    filelock::unlock(lock)
    quit(status=0)
  }
}
start <- proc.time()[["elapsed"]]
fit <- bdynets::gls_load_draws(compact)
cfg <- fit$control
study <- asNamespace("bdynets")
tr <- fit$split$train
path <- if (identical(cfg$selection,"amplitude")) list(D=matrix(1,nrow(fit$pairs),1L)) else
  study$.gls_study_build_dss_path(fit, fit$X[tr,,drop=FALSE],
   fit$covariates[tr,,drop=FALSE],fit$Y[tr,,drop=FALSE],0,cfg)
seed <- function(label) bdynets::gls_study_seed(label,0,cfg)
ids <- study$balanced_indices(fit$chain_id,cfg$predictive_draws,seed("protocol paired test draws"))
predict <- grid_predictor(fit,scripts,environment(),ids,seed("protocol paired test states"))
positions <- length(fit$split$validation)+seq_along(test)
intervals <- forecasts <- list()
for (key in intersect(methods,c("GLS","GLSS"))) {
  decision <- if(key=="GLS") "continuous" else "paired_1se"
  j <- unname(saved$decisions[decision])
  if(key=="GLSS" && j==unname(saved$decisions["continuous"])) {
    forecasts[[key]] <- forecasts[["GLS"]]
    intervals[[key]] <- intervals[["GLS"]]
    next
  }
  lambda <- predict(path$D[,j])[positions,,,drop=FALSE]
  mu <- rowMeans(lambda,dims=2L)
  stopifnot(isTRUE(all.equal(unname(mu),unname(saved$predictions[[as.character(j)]]),tolerance=1e-10)))
  forecasts[[key]] <- unname(mu)
  intervals[[key]] <- count_mixture_intervals(lambda,c(.05,.95),fit$nb_size[ids])
}
rm(predict,lambda,fit,path); invisible(gc())
read_matrix <- function(file) unname(as.matrix(read.csv(file,header=FALSE)))
for(key in methods[!methods %in% c("GLS","GLSS")]) {
  method_dir <- file.path(s4_methods(folder),key)
  mu <- read_matrix(file.path(method_dir,"test-mean.csv"))
  forecasts[[key]] <- mu
  if(key=="graph-wavenet") next
  if(key=="sa-pgss") {
    s <- readRDS(file.path(method_dir,"fit.rds"))
    stopifnot(s$panel_sha256==panel_hash)
    original_filter <- getFromNamespace(".gls_sa_pgss_filter","bdynets")
    stopifnot(digest::digest(body(original_filter),algo="sha256")==
                unname(s$source_hashes[".gls_sa_pgss_filter"]))
    lo <- hi <- old_lo <- old_hi <- replay_mean <- matrix(NA_real_,nrow(y),ncol(y))
    for(a in seq_len(ncol(y))) {
      edge_seed <- as.integer((as.double(s$settings$seed)+104729*a)%%(.Machine$integer.max-1)+1)
      set.seed(as.integer((as.double(edge_seed)+1)%%(.Machine$integer.max-1)+1))
      z <- replay_sa_pgss_intervals(p$Y[,a],s$selected[a,],s$settings$particles,test)
      replay_mean[,a] <- z[,"mean"]
      lo[,a] <- z[,"lower90"]; hi[,a] <- z[,"upper90"]
      old_lo[,a] <- z[,"lower95"]; old_hi[,a] <- z[,"upper95"]
    }
    stopifnot(isTRUE(all.equal(mu,replay_mean,tolerance=1e-10)),
       isTRUE(all.equal(old_lo,read_matrix(file.path(method_dir,"test-lower.csv")),tolerance=0)),
       isTRUE(all.equal(old_hi,read_matrix(file.path(method_dir,"test-upper.csv")),tolerance=0)))
    intervals[[key]] <- list(lower=lo,upper=hi)
  } else {
    dist <- poisson_count_forecast(y,mu,level=.90)
    intervals[[key]] <- dist[c("lower","upper")]
  }
}
scores <- do.call(rbind,lapply(methods,function(key) {
  mu <- forecasts[[key]]
  bounds <- intervals[[key]]
  z <- forecast_metrics(y,mu,bounds$lower,bounds$upper)
  old <- old_scores[old_scores$method==key,]
  dev <- mean(2*(dpois(y,y,log=TRUE)-dpois(y,mu,log=TRUE)))
  stopifnot(nrow(old)==1L,old$panel_sha256==panel_hash,
            abs(z["mae"]-old$MAE)<1e-8, abs(dev-old$deviance)<1e-8)
  data.frame(replicate=rep_id,rho,method=key,panel_sha256=panel_hash,test_cells=length(y),
       MAE=unname(z["mae"]),RMSE=unname(z["rmse"]),Coverage90=unname(z["coverage"])*100,
       Width90=unname(z["mean_width"]),deviance=dev)
}))
result <- list(identity=identity,scores=scores,intervals=intervals,
    elapsed=proc.time()[["elapsed"]]-start,
    notes=c(GLS="5th/95th quantiles of the equally weighted posterior count mixture",
            sa_pgss="5th/95th empirical count quantiles from the original predictive particles",
            poisson="fitted Poisson quantiles",graph_wavenet="point forecasts only"))
temporary <- paste0(output,".tmp")
saveRDS(result,temporary)
if(!file.rename(temporary,output)) stop("Unable to publish score file")
filelock::unlock(lock)
print(scores[,c("method","MAE","RMSE","Coverage90","Width90")],row.names=FALSE)
cat("Elapsed",result$elapsed,"seconds\n")

