# Replay saved fits and report the four forecast metrics.
# Rscript --vanilla run_four_metrics.R ROOT [FIRST LAST WORKERS GRID_SCRIPTS]
main <- function() {
  args <- commandArgs(TRUE)
  if(!length(args) || length(args)>5L)
    stop("Usage: run_four_metrics.R ROOT [FIRST LAST WORKERS GRID_SCRIPTS]")
  file_arg <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
  here <- dirname(normalizePath(gsub("~+~"," ",file_arg,fixed=TRUE)))
  root <- normalizePath(args[1],mustWork=TRUE)
  modern <- dir.exists(file.path(root,"replicates")) && basename(root) == "study4-sign-reversal"
  if (modern) Sys.setenv(BDYNETS_FLAT_STUDY_ROOT=root)
  first <- if(length(args)>=2L) as.integer(args[2]) else 1L
  last <- if(length(args)>=3L) as.integer(args[3]) else 50L
  workers <- if(length(args)>=4L) as.integer(args[4]) else 3L
  stopifnot(!anyNA(c(first,last,workers)),first>=1,last>=first,last<=100,workers>=1)
  scripts <- if(length(args)>=5L) args[5] else
    file.path(here,"..","directed-grid","paired-panel","scripts")
  scripts <- normalizePath(scripts,mustWork=TRUE)
  out <- file.path(if(modern) file.path(root,"reports") else root,"four-metrics-90")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  rscript <- file.path(R.home("bin"),if(.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  cases <- expand.grid(rho=c(15L,20L,25L,30L),rep=seq.int(first,last))
  jobs <- lapply(seq_len(nrow(cases)),function(i) {
    row <- cases[i,]
    label <- file.path(sprintf("rep-%03d",row$rep),sprintf("rho-%03d",row$rho))
    if (modern) label <- file.path(sprintf("rho-%03d",row$rho),sprintf("rep-%03d",row$rep))
    target <- file.path(out,label)
    dir.create(target,recursive=TRUE,showWarnings=FALSE)
    list(label=label,command=rscript,
         args=c("--vanilla",shQuote(file.path(here,"score_four_metrics.R")),
                shQuote(file.path(root,label)),shQuote(file.path(target,"scores.rds")),
                shQuote(scripts)),log=file.path(target,"replay.log"))
  })
  run <- function(job) {
    status <- system2(job$command,job$args,stdout=job$log,stderr=job$log)
    list(label=job$label,status=status,log=job$log)
  }
  Sys.setenv(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",
             R_LIBS=paste(.libPaths(),collapse=.Platform$path.sep))
  if(workers==1L) results <- lapply(jobs,run) else {
    cl <- parallel::makePSOCKcluster(min(workers,length(jobs)))
    on.exit(parallel::stopCluster(cl))
    results <- parallel::parLapplyLB(cl,jobs,run)
  }
  bad <- vapply(results,function(x) x$status!=0L,logical(1))
  if(any(bad)) {
    print(results[bad])
    stop("Incomplete panels. Inspect the listed logs, then rerun the same command.")
  }
  status <- system2(rscript,c("--vanilla",shQuote(file.path(here,"summarize_four_metrics.R")),
      shQuote(out),first,last))
  if(status!=0L) stop("Summary failed.")
  cat("Completed four-metric evaluation for",length(jobs),"panels.\n")
}
main()

