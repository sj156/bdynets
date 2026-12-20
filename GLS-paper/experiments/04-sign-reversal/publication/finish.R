s4p_free <- function(ctx) {
  free <- as.numeric(ps::ps_disk_usage(ctx$out)$available)/1024^3
  if (length(free)!=1L || !is.finite(free)) stop("Cannot determine free space.")
  free
}

s4p_batch <- function(ctx,rows,per,reserve) {
  children <- list()
  on.exit(for (p in children) if (p$is_alive()) p$kill_tree(), add=TRUE)
  for (i in seq_len(nrow(rows))) {
    row <- rows[i,]
    dir.create(row$dir,recursive=TRUE,showWarnings=FALSE)
    task <- tempfile(fileext=".rds")
    saveRDS(list(config=s4p_config(ctx,row),row=row,per=per,libraries=.libPaths(),
                 artifacts=s4p_artifacts),task)
    message(format(Sys.time()),"  ",row$design,"  ",row$case,"  replicate ",row$replicate)
    children[[i]] <- processx::process$new(file.path(R.home("bin"),"Rscript"),
      c("--vanilla",file.path(ctx$config$here,"publication","worker.R"),task),
      stdout=file.path(row$dir,"publication-worker.log"),stderr="2>&1",cleanup_tree=TRUE)
  }
  repeat {
    alive <- which(vapply(children,function(p) p$is_alive(),logical(1)))
    if (!length(alive)) break
    children[[alive[1L]]]$wait(timeout=3000L)
    if (s4p_free(ctx)<reserve) stop("Disk reserve reached. Free space and repeat run.")
  }
  failed <- which(vapply(children,function(p) p$get_exit_status()!=0L,logical(1)))
  if (length(failed)) stop("Worker failed. See ",file.path(rows$dir[failed[1L]],"publication-worker.log"))
}

s4p_finish <- function(ctx,jobs,cores,reserve) {
  cores <- min(cores,unname(parallelly::availableCores(logical=FALSE)))
  per <- if (ctx$config$profile=="full") 4L else min(3L,cores)
  pending <- which(jobs$required & jobs$status!="complete")
  if (length(pending) && cores<per) stop("Allow four physical cores for a full fit.")
  priority <- match(jobs$status[pending],c("rescore","resume","retry","new"))
  pending <- pending[order(priority,jobs$rho[pending]!=.25,jobs$replicate[pending])]
  while (length(pending)) {
    n <- min(length(pending),cores %/% per,floor((s4p_free(ctx)-reserve)/2))
    if (n<1L) stop("Free disk space must exceed the reserve by at least 2 GiB per new worker.")
    take <- head(pending,n)
    rows <- jobs[take,names(ctx$rows),drop=FALSE]
    tryCatch(s4p_batch(ctx,rows,per,reserve),finally={
      jobs[take,] <- s4p_scan(ctx,rows,check_inputs=FALSE)
      s4p_inventory(ctx,jobs,FALSE)
    })
    if (!all(jobs$status[take]=="complete")) stop("A scheduled job did not verify. Check inventory.csv.")
    pending <- tail(pending,-n)
  }
  jobs
}
