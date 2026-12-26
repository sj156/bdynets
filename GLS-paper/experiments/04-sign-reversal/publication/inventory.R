# Verify existing adaptive records without loading any posterior draws.
s4p_artifacts <- file.path("adaptive-gls", c("fit.rds","scored.rds","pairs.csv","scores.csv",
    "validation-path.csv","diagnostics.csv","chain-signs.csv","support-agreement.csv"))

s4p_config <- function(ctx, row) {
  config <- ctx$config
  if (row$design=="mixed") config$runtime$mixed_scorer <- ctx$mixed_scorer
  config
}

s4p_busy <- function(path) {
  if (!file.exists(path)) return(FALSE)
  handle <- filelock::lock(path,timeout=0)
  if (is.null(handle)) return(TRUE)
  filelock::unlock(handle)
  FALSE
}

s4p_inspect <- function(ctx,row,inputs) {
  folder <- row$dir
  case <- dirname(folder)
  config <- s4p_config(ctx,row)
  schedule <- s4_chain_schedule(config$profile)
  completed <- sum(file.exists(file.path(folder,sprintf("chain_%d.rds",seq_len(schedule$n_chains)))))
  result <- function(status,detail="",id="",seconds=NA_real_)
    data.frame(status,completed_chains=completed,detail,record_sha256=id,elapsed_seconds=seconds)
  if (any(vapply(file.path(folder,c("job.lock","fit.lock","score.lock")),s4p_busy,logical(1))))
    return(result("busy"))
  path <- file.path(folder,"job.rds")
  if (!file.exists(path)) {
    if (length(list.files(folder,pattern="[.]rds$")) || dir.exists(file.path(folder,"draws")))
      stop("Unregistered artifacts. Inspect this fit before continuing.")
    return(result(if(inputs) "new" else "no-data"))
  }
  if (!inputs) stop("Input is missing for a recorded job.")
  job <- readRDS(path)
  id <- job$identity
  expected <- list(runtime=config$runtime,profile=config$profile,method="adaptive-gls",
    replicate=row$replicate,seed=927114L+(row$replicate-1L)*1009L,compiler=NULL,
    inputs=s4_hash(setNames(s4_inputs(case),c("data.rds","truth.rds"))),
    torch=NULL,glmnet=NULL,sampling=schedule,specification="adaptive-hierarchical-calendar-v3")
  # The frozen Linux add-on still uses its original, strictly identical runtime.
  if (!identical(id,expected) && !(exists("s4_same_identity",mode="function") &&
                                   s4_same_identity(id,expected,config$here)))
    stop("Different inputs, runtime or settings. Use the original checkout and R library.")
  sha <- digest::digest(file=path,algo="sha256")
  if (identical(job$status,"complete")) {
    artifacts <- setNames(file.path(case,s4p_artifacts),s4p_artifacts)
    if (!all(file.exists(artifacts)) || !identical(job$hashes,s4_hash(artifacts)))
      stop("Saved outputs differ from the completed job record.")
    return(result("complete",id=sha,seconds=job$elapsed_seconds))
  }
  if (!job$status %in% c("running","failed")) stop("Unknown job status.")
  if (completed || file.exists(file.path(folder,"fit.rds")) || dir.exists(file.path(folder,"draws"))) {
    store <- readRDS(file.path(folder,"draw_store.rds"))
    if (!dir.exists(store$path) || !startsWith(normalizePath(store$path,winslash="/",mustWork=TRUE),
        paste0(normalizePath(folder,winslash="/",mustWork=TRUE),"/")))
      stop("Restore the original draw store at the original path.")
  }
  status <- if (file.exists(file.path(folder,"fit.rds"))) "rescore" else if (completed) "resume" else "retry"
  result(status,if(is.null(job$error)) "" else job$error,sha)
}

s4p_scan <- function(ctx, rows, check_inputs=TRUE) {
  do.call(rbind,lapply(seq_len(nrow(rows)),function(i) {
    row <- rows[i,]
    report <- tryCatch({
      present <- !check_inputs || s4p_inputs(row,ctx)
      s4p_inspect(ctx,row,present)
    },error=function(e) data.frame(status="invalid",completed_chains=NA_integer_,
      detail=conditionMessage(e),record_sha256="",elapsed_seconds=NA_real_))
    cbind(row,report)
  }))
}

s4p_inventory <- function(ctx,jobs,print_counts=TRUE) {
  path <- file.path(ctx$out,"inventory.csv")
  bdynets::bdynets_atomic_write(path,function(p) write.csv(jobs,p,row.names=FALSE))
  required <- jobs[jobs$required,]
  if (print_counts) {
    label <- sprintf("%s %.2f",jobs$design,jobs$rho)
    print(table(panel=label,status=jobs$status))
    message(sum(required$status=="complete"), "/", nrow(required)," required fits verified. ",
            "See ",path)
  }
  bad <- required$status %in% c("busy","invalid")
  if (any(bad)) stop("Resolve the flagged job before continuing. ", required$dir[which(bad)[1L]]," ",
                     required$detail[which(bad)[1L]],call.=FALSE)
  invisible(jobs)
}
