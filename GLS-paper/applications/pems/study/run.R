# The existing parent command checks its own code, build and result hashes.
# GLSS has a separate signature and uses the original vanilla forecast label.
source_checksum <- function(paths) {
  h <- unname(tools::md5sum(paths))
  if (anyNA(h)) stop("Missing PeMS dependency or result.")
  h
}

pems_parent <- function(root,id) {
  folder <- fit_path(root,id)
  files <- c("predictions.csv","fit.rds","diagnostics.csv",
             if (id=="adaptive_gls") "acceptance.csv")
  if (!file.exists(file.path(folder,"complete.rds"))) stop("Missing ",id," fit. Use --action=run.")
  if (!identical(readRDS(file.path(folder,"complete.rds")),source_checksum(file.path(folder,files))))
    stop("Stored ",id," results changed.")
  read.csv(file.path(folder,"predictions.csv"))
}

pems_glss <- function(root,panel,study,run=FALSE) {
  parent <- pems_parent(root,"gls")
  dest <- file.path(root,"gls","projection")
  if (run) dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  if (!dir.exists(dest)) stop("Missing GLSS projection. Use --action=run.")
  lock <- filelock::lock(file.path(dest,"job.lock"),timeout=1000L)
  if (is.null(lock)) stop("Another process is projecting this fit.")
  on.exit(filelock::unlock(lock))
  key <- source_checksum(c(file.path(root,"data.rds"),file.path(fit_path(root,"gls"),"complete.rds"),
                         file.path(study,c("projection.R","run.R"))))
  fp <- file.path(dest,"manifest.rds")
  save <- function(x,p) bdynets::bdynets_atomic_write(p,function(tmp) saveRDS(x,tmp))
  if (!file.exists(fp) && run) save(key,fp)
  if (!identical(readRDS(fp),key)) stop("GLSS inputs changed. Choose a fresh results directory.")
  done <- file.path(dest,"complete.rds")
  files <- file.path(dest,c("selection.rds","predictions.csv"))
  if (!file.exists(done)) {
    if (!run) stop("Incomplete GLSS projection. Use --action=run.")
    fit <- readRDS(file.path(fit_path(root,"gls"),"fit.rds"))
    settings <- pems_settings(panel)
    stopifnot(fit$control$seed==settings$seed,fit$control$n_chains==settings$chains,
              fit$control$n_iter==settings$iterations,fit$control$predictive_draws==settings$draws)
    for (chain in fit$chains) {
      chunks <- chain$draw_chunks
      stopifnot(length(chunks$files)>0L,all(source_checksum(file.path(fit$draw_store$path,chunks$files))==
                  chunks$hashes))
    }
    selection <- pems_dss(fit,panel$workday,settings,dest)
    save(selection,files[1])
    z <- pems_project(fit,panel$workday,selection$d,parent)
    bdynets::bdynets_atomic_write(files[2],function(tmp) write.csv(z,tmp,row.names=FALSE))
    save(source_checksum(files),done)
  }
  stopifnot(identical(readRDS(done),source_checksum(files)))
  s <- readRDS(files[1])
  z <- read.csv(files[2])
  stopifnot(sum(s$path$one_se)==1L,identical(s$validation,panel$workday$split$validation),
            s$valid==sum(panel$workday$quality_mask[s$validation,]),
            all(s$d[s$terms$own]==1),all(z$model=="glss"))
  if (all(s$d==1)) stopifnot(isTRUE(all.equal(parent[,-1],z[,-1],tolerance=1e-12)))
  message("Verified GLSS, ",s$path$n_selected_neighbors[s$path$one_se]," retained neighbor terms.")
  list(selection=s,forecast=z)
}
