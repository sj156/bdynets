# The original five-stream-per-replicate allocation is preserved.
s4_data <- function(config,rep) {
  folder <- s4_rep(config$data_root,rep)
  lock <- s4_lock(file.path(folder,"data.lock"),wait=TRUE);on.exit(filelock::unlock(lock))
  # Only the first download/extraction is serialized across replicates.
  download <- s4_lock(file.path(config$data_root,"provenance","download.lock"),wait=TRUE)
  ready <- all(file.exists(file.path(config$data_root,"provenance",
    c("changepoints_1.1.0.tar.gz","changepoints/R/SEPP.R"))))
  if(ready) {filelock::unlock(download);download<-NULL}
  on.exit(if(!is.null(download)) filelock::unlock(download),add=TRUE)
  manifest <- file.path(folder,"panels.csv")
  if(!file.exists(manifest)) s4_script(config,"generate.R",c(config$data_root,rep,rep),file.path(folder,"data.log"))
  saved <- read.csv(manifest)
  stopifnot(identical(saved$case,c("rho-015","rho-020","rho-025","rho-030")),all(saved$replicate==rep))
  if (!all(saved$master_seed==20261129L) ||
      !identical(as.integer(saved$stream_number),5L*(rep-1L)+seq_len(nrow(saved))))
    stop("Frozen Study 4 panel manifest has the wrong RNG allocation: ",manifest)
  if (rep==1L) {
    original <- read.csv(file.path(config$here,"reference","pilot-001","panels.csv"))
    if (!identical(saved$panel_sha256,original$panel_sha256) ||
        !identical(saved$truth_sha256,original$truth_sha256))
      stop("Study 4 replicate 1 differs from the original manuscript panels.")
  }
  for(i in seq_len(nrow(saved))) {
    paths <- s4_inputs(s4_case(folder,saved$case[i]))
    stopifnot(identical(unname(s4_hash(paths)),unname(unlist(saved[i,c("panel_sha256","truth_sha256")]))))
  }
  invisible(folder)
}
s4_copy_inputs <- function(config,rep,id) {
  if(s4_flat()) return(s4_case(s4_rep(config$data_root,rep),id))
  source <- s4_rep(config$data_root,rep);target <- s4_rep(config$output,rep)
  lock <- s4_lock(file.path(target,"inputs.lock"),wait=TRUE);on.exit(filelock::unlock(lock))
  files <- c("panels.csv",file.path(id,c("panel.rds","truth.rds","rng-stream.rds")))
  for(relative in files) {
    from <- file.path(source,relative);to <- file.path(target,relative)
    dir.create(dirname(to),recursive=TRUE,showWarnings=FALSE)
    if(file.exists(to)) {
      if(!identical(unname(s4_hash(from)),unname(s4_hash(to)))) stop("Frozen output input differs: ",to)
    } else if(!file.copy(from,to)) stop("Could not copy ",from)
  }
  file.path(target,id)
}
