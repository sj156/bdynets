# Run the published-panel sa-PGSS comparison with the bdynets paper benchmark.
# Rscript --vanilla benchmark_sa_pgss.R REP_DIR [workers] [rho-NNN]
source_file_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(gsub("~+~", " ", source_file_arg, fixed=TRUE))), "study_io.R"))
source(file.path(dirname(normalizePath(gsub("~+~", " ", source_file_arg, fixed=TRUE))), "driver-options.R"))
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:3)
replication <- normalizePath(args[1], mustWork = TRUE)
workers <- if (length(args) >= 2L) as.integer(args[2]) else 1L
rep_id <- as.integer(sub("^rep-", "", basename(replication)))
stopifnot(is.finite(rep_id), rep_id >= 1L, is.finite(workers), workers >= 1L)
seed <- 20260912L + 1009L * (rep_id - 1L)

fit_series <- function(i, y, split, seed) {
  # The API offsets the RNG seed by 104729 times the column index. This
  # preserves its original streams when an independent series runs alone.
  local_seed <- seed + 104729L * (i - 1L)
  fit <- bdynets::gls_sa_pgss(y[, i, drop=FALSE], split$train, split$validation,
                             split$test, seed=local_seed)
  selected <- fit$selected[1L,,drop=FALSE]
  edge_seed <- as.integer((as.double(seed) + 104729 * i) %% (.Machine$integer.max - 1) + 1)
  interval_seed <- as.integer((as.double(edge_seed) + 1) %% (.Machine$integer.max - 1) + 1)
  set.seed(interval_seed)
  # Supplementary mean replay with the validation-selected parameters.
  # Test forecasts above come directly from the package's public API.
  native_filter <- getFromNamespace(".gls_sa_pgss_filter", "bdynets")
  valid <- native_filter(y[,i], selected, fit$provenance$particles, split$validation)
  fit$validation_mean <- valid[,"mean"]
  fit
}

save_panel <- function(folder, cluster) {
  path <- file.path(folder,s4_data_name())
  p <- readRDS(path)
  split <- p$split
  y <- p$Y
  stopifnot(identical(dim(y),c(450L,30L)), identical(as.integer(split$train),1:300),
            identical(as.integer(split$validation),301:375), identical(as.integer(split$test),376:450))
  dest <- file.path(s4_methods(folder),"sa-pgss")
  dir.create(dest, recursive=TRUE, showWarnings=FALSE)
  hash <- study_sha256(path)
  message("sa-PGSS: ",basename(folder)," (",ncol(y)," series, 84 candidate settings)")
  run <- if (is.null(cluster)) function(X,FUN,...) lapply(X,FUN,...) else
    function(X,FUN,...) parallel::parLapplyLB(cluster,X,FUN,...)
  fits <- run(seq_len(ncol(y)),fit_series,y=y,split=split,seed=seed)
  values <- function(name) {
    m <- do.call(cbind,lapply(fits,"[[",name))
    colnames(m) <- colnames(y)
    m
  }
  means <- values("mean")
  lower <- values("lower")
  upper <- values("upper")
  lp <- values("logprob")
  actual <- y[split$test,,drop=FALSE]
  val <- values("validation_mean")
  scores <- values("validation_scores")
  selected <- do.call(rbind,lapply(fits,"[[","selected"))
  rownames(selected) <- colnames(y)
  ix <- apply(scores,2L,which.max)
  settings <- fits[[1L]]$provenance
  stopifnot(all(dim(scores)==c(84L,30L)), all(is.finite(scores)),
            all(is.finite(c(means,lp,val,lower,upper))), all(means>0), all(val>0),
            all(lower>=0 & lower<=upper), all(dim(means)==dim(actual)),
            all(as.matrix(selected)==as.matrix(settings$grid[ix,,drop=FALSE])),
            settings$tuning_particles==300L, settings$particles==2000L)
  dev <- means - actual
  pos <- actual>0
  dev[pos] <- dev[pos] + actual[pos] * log(actual[pos]/means[pos])
  write_matrix <- function(x,name) write.table(unname(x),file.path(dest,name),sep=",",
                                               col.names=FALSE,row.names=FALSE,quote=FALSE)
  write_matrix(means,"test-mean.csv")
  write_matrix(val,"validation-mean.csv")
  write_matrix(lp,"test-logprob.csv")
  write_matrix(lower,"test-lower.csv")
  write_matrix(upper,"test-upper.csv")
  settings$seed <- seed
  saved <- list(settings=settings,selected=selected,validation_scores=scores,
    split=split,panel_sha256=hash,bdynets_version=as.character(packageVersion("bdynets")),
    source_hashes=vapply(c("gls_sa_pgss",".gls_sa_pgss_filter"), function(name)
      digest::digest(body(getFromNamespace(name,"bdynets")),algo="sha256"),character(1)))
  saveRDS(saved,file.path(dest,"fit.rds"))
  summary <- data.frame(method="sa-pgss",mae=mean(abs(actual-means)),deviance=2*mean(dev),
                        test_cells=length(means),panel_sha256=hash,log_score=mean(lp),
                        coverage95=mean(actual>=lower & actual<=upper),width95=mean(upper-lower))
  write.csv(summary,file.path(dest,"metrics.csv"),row.names=FALSE)
  print(summary[c("method","mae","deviance")],row.names=FALSE)
}

main <- function() {
  cluster <- NULL
  if (workers > 1L) {
    cluster <- parallel::makePSOCKcluster(min(30L, workers))
    on.exit(parallel::stopCluster(cluster))
    parallel::clusterCall(cluster, function(paths) { .libPaths(paths); NULL }, .libPaths())
  }
  cases <- c("rho-015", "rho-020", "rho-025", "rho-030")
  if (length(args) == 3L) cases <- match.arg(args[3], cases)
  for (case in cases) save_panel(s4_case(replication,case), cluster)
}
main()
