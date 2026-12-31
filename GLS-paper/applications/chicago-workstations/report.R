#!/usr/bin/env Rscript
# Merge verified result receipts on a single host. No fitting or remote access.
root <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
for(path in c("launch.R","stream.R","metrics.R","reporting/distribution.R","reporting/groups.R",
              "reporting/diagnostics.R","reporting/paired.R","reporting/html.R"))
  source(file.path(root,path))
args <- commandArgs(TRUE)
if(any(!grepl("^--(mac|linux|output|profile|panels|cores)=.+$",args)))stop("Unexpected report argument.")
# Some BLAS implementations read their configuration before R starts.
blas_vars <- setdiff(study_thread_vars,"BDYNETS_NEURAL_THREADS")
if(any(Sys.getenv(blas_vars)!="1")) {
  if(Sys.getenv("CHICAGO_REPORT_REEXEC")=="yes")stop("R startup reset the single-thread environment.")
  study_threads()
  Sys.setenv(CHICAGO_REPORT_REEXEC="yes")
  rc <- system2(file.path(R.home("bin"),"Rscript"),
                shQuote(c("--vanilla",file.path(root,"report.R"),args)))
  quit(save="no",status=rc)
}
get_arg <- function(key,default=NULL) {
  prefix <- paste0("--",key,"=")
  v <- args[startsWith(args,prefix)]
  if(length(v)>1L)stop("Duplicate --",key)
  if(!length(v)) {
    if(is.null(default))stop("Specify --",key,"=PATH")
    return(default)
  }
  substring(v,nchar(prefix)+1L)
}
profile <- get_arg("profile","smoke")
stopifnot(profile%in%c("smoke","full"))
# Enforce the requested and profile budgets plus all known host or scheduler
# limits. Some macOS installations return NA from detectCores().
score_cores <- function(requested,limit) {
  if(!grepl("^[1-9][0-9]*$",requested))stop("--cores must be a positive integer.")
  affinity <- tryCatch(length(parallel::mcaffinity()),error=function(e)0L)
  allocation <- suppressWarnings(as.numeric(Sys.getenv(c("SLURM_CPUS_PER_TASK",
        "SLURM_CPUS_ON_NODE","PBS_NP","NSLOTS","LSB_DJOB_NUMPROC","MC_CORES"))))
  caps <- c(as.numeric(requested),limit,parallel::detectCores(),affinity,allocation)
  if(file.exists("/sys/fs/cgroup/cpu.max")) {
    values <- tryCatch(readLines("/sys/fs/cgroup/cpu.max",n=1L),error=function(e)"")
    pair <- suppressWarnings(as.numeric(strsplit(values," +")[[1L]]))
    if(length(pair)==2L && all(is.finite(pair)) && min(pair)>0)
      caps <- c(caps,max(1L,floor(pair[1L]/pair[2L])))
  }
  as.integer(min(caps[is.finite(caps)&caps>0]))
}
limit <- study_budget(profile)$chains
requested <- get_arg("cores",as.character(limit))
cores <- score_cores(requested,limit)
message("Scoring sequential jobs and chunks with up to ",cores," CPU threads (requested ",requested,").")
panels <- strsplit(get_arg("panels",study_panels(profile)),",",fixed=TRUE)[[1L]]
paths <- c("mac-mini"=get_arg("mac"),linux=get_arg("linux"))
paths <- vapply(paths,function(x) normalizePath(path.expand(x),mustWork=TRUE),"")
for (p in paths) if(!dir.exists(file.path(p,profile)))
  stop("Pass the directory containing ",profile,"/ under ",p)
plan <- do.call(rbind,lapply(names(paths),function(h){
  data.frame(host=h,study_plan(root,profile,panels,host=h))
}))
stopifnot(!anyDuplicated(plan$job))
dest <- path.expand(get_arg("output"))
if(dir.exists(dest)&&length(list.files(dest,all.files=TRUE,no..=TRUE)))
   stop("Choose a fresh --output report directory.")
if(!dir.exists(dest))stopifnot(dir.create(dest,recursive=TRUE))
for(k in c("Rcpp","matrixStats"))if(!requireNamespace(k,quietly=TRUE))stop("Install ",k," before reporting.")
Rcpp::sourceCpp(file.path(root,"reporting","quad.cpp"),cacheDir=tempdir())
write.csv(plan,file.path(dest,"plan.csv"),row.names=FALSE)
capture.output(cat("Requested CPU threads",requested,"effective limit",cores,"\n"),
               sessionInfo(),file=file.path(dest,"session.txt"))

score_one <- function(a,d,folder,target,W) {
  res <- read_result(a,folder)
  m <- a$method
  x <- res$result
  meta <- x$metadata
  stopifnot(identical(res$observed,d$Y[d$te,,drop=FALSE]),identical(res$mask,d$mask),
            identical(res$time_labels,d$time[d$te]),identical(colnames(x$mu),colnames(d$Y)))
  if(m=="seasonal")stopifnot(all(x$mu==d$seasonal))
  if(m=="persistence")stopifnot(all(x$mu==d$lag_counts[["1"]][d$te,]))
  save_job <- function(z,name)if(NROW(z))write.csv(z,file.path(target,paste0(a$job,"-",name,".csv")),row.names=FALSE)
  warnings <- character()
  pts <- totals <- groups_paired <- overall <- group_summary <- NULL
  if(m%in%study_bayes){
    cfg <- meta$control
    stopifnot(cfg$seed==a$seed,meta$prediction_seed==a$seed+20000L,
       cfg$n_iter==a$iterations,cfg$burn_mcmc==a$warmup,cfg$thin==a$thin,
       length(meta$draws)==a$forecasts,cfg$matched==if(m=="gls")"GLS" else "RE-GLS")
    n <- (a$iterations-a$warmup)%/%a$thin
    chains <- a$chains
    stopifnot(cfg$n_chains==chains,a$forecasts%%chains==0L)
    if(a$profile=="full")
      stopifnot(chains==study_budget("full")$chains,n==20000L,cfg$burn_mcmc==3000L,cfg$thin==1L,
                a$forecasts==2000L*chains,length(x$prediction$chunks)==100L,
                all(lengths(x$prediction$chunk_draws)==20L*chains))
    size <- a$forecasts%/%chains
    pick <- as.integer(ceiling((seq_len(size)-.5)*n/size))
    stopifnot(identical(as.integer(meta$draws),as.integer(outer(pick,(seq_len(chains)-1L)*n,"+"))))
    score <- chicago_scores(d,x,folder,cores)
    pts <- score$point
    totals <- score$totals
    audit <- audit_fit(meta,score$stability,a$profile)
    warnings <- audit$flags
    overall <- data.frame(method=m,audit$summary)
    group_summary <- data.frame(method=m,score$groups$summary)
    groups_paired <- score$groups$paired
    for(k in c("continuous","splits","occupancy"))save_job(audit[[k]],k)
    save_job(score$chains,"chains")
    save_job(meta$diagnostics,"package-diagnostics")
    save_job(score$groups$origins,"group-draw-scores")
    save_job(groups_paired,"group-pairs")
    save_job(score$groups$sites,"group-map")
  } else if(m%in%study_counts){
    pts <- count_marginal(res$observed[d$mask],x$mu[d$mask])
    if(is.null(pts))warnings <- c(warnings,"Extreme point forecasts, plug-in distribution unavailable")
    if(any(is.infinite(pts$NLPD)))warnings <- c(warnings,"Impossible observed counts under plug-in distribution")
    if(NROW(meta$kkt_recovery)) {
      warnings <- c(warnings,"Training KKT optimizer continued")
      save_job(meta$kkt_recovery,"kkt-recovery")
    }
    if(m%in%c("pnar","ridge","lasso")) {
      stopifnot(all(meta$validation_rows==range(tail(d$tr,8))),
        identical(which(meta$tuning$selected),which.min(meta$tuning$mae)))
      save_job(meta$tuning,"validation")
    }
  }
  values <- score_matrix(d,x$mu,pts,totals,W)
  stopifnot(isTRUE(all.equal(unname(values[1L,"RMSE"]),unname(res$row$RMSE),tolerance=1e-8)))
  cell <- data.frame(time=d$time[d$te[row(d$mask)[d$mask]]],site=colnames(d$Y)[col(d$mask)[d$mask]],
      observed=res$observed[d$mask],mean_or_point=x$mu[d$mask])
  if(!is.null(pts))cell <- cbind(cell,pts)
  save_job(cell,"forecasts")
  list(status=if(length(warnings))"warning" else res$row$status,
       note=paste(c(res$row$note[nzchar(res$row$note)],warnings),collapse=" | "),
       scores=values,audit=overall,group_pairs=groups_paired,group_summary=group_summary,
       digest=readRDS(file.path(folder,"receipt.rds"))$digest)
}

panel_report <- function(panel) {
  d <- readRDS(file.path(root,"data",paste0(panel,".rds")))
  target <- file.path(dest,panel)
  stopifnot(dir.create(target))
  jobs <- plan[plan$panel==panel,,drop=FALSE]
  W <- month_weights(length(d$te))
  save_table <- function(z,name)if(NROW(z))write.csv(z,file.path(target,paste0(name,".csv")),row.names=FALSE)
  status <- jobs[c("host","panel","method","job","seed")]
  status$status <- "pending";status$note <- status$sha256 <- ""
  individual <- checks <- group_pairs <- group_scores <- list()
  for(i in seq_len(nrow(jobs))) {
    a <- jobs[i,]
    message("Reading ",a$job)
    folder <- file.path(paths[[a$host]],profile,a$job)
    if(!file.exists(file.path(folder,"receipt.rds"))) {
      failure <- file.path(folder,"failure.rds")
      if(file.exists(failure)){
        status$status[i] <- "failed"
        status$note[i] <- tryCatch(paste(readRDS(failure),collapse=" "),error=conditionMessage)
      } else status$note[i] <- "No verified receipt"
      next
    }
    z <- tryCatch(score_one(a,d,folder,target,W),error=function(e)list(status="failed",note=conditionMessage(e)))
    status$status[i] <- z$status
    status$note[i] <- z$note
    if(z$status=="failed") {message(a$job," failed verification or scoring: ",z$note);next}
    status$sha256[i] <- z$digest
    individual[[a$job]] <- z$scores
    checks[[a$method]] <- z$audit
    group_pairs[[a$method]] <- z$group_pairs
    group_scores[[a$method]] <- z$group_summary
    gc(verbose=FALSE)
  }
  save_table(status,"jobs")
  complete <- status$status%in%c("ok","warning")
  scores <- monthly <- pairs <- diagnostics <- group_stats <- ranges <- NULL
  if(any(complete)) {
    line <- function(x)as.data.frame(x[1L,,drop=FALSE])
    by_seed <- cbind(status[complete,c("method","seed","status")],
                     do.call(rbind,lapply(individual,line)))
    save_table(by_seed,"scores-by-seed")
    # Average losses after recomputing them per seed per bootstrap sample.
    # Any missing seed suppresses that method in the combined comparison.
    indices <- split(seq_len(nrow(jobs)),jobs$method)
    indices <- Filter(function(ii)all(complete[ii]),indices)
    if(length(indices)) {
      values <- lapply(indices,function(ii)Reduce(`+`,individual[jobs$job[ii]])/length(ii))
      scores <- data.frame(method=names(indices),seeds=lengths(indices),
             status=vapply(indices,function(ii)if(any(status$status[ii]=="warning"))"warning" else "ok",""),
             do.call(rbind,lapply(values,line)),row.names=NULL)
      scores <- scores[order(scores$RMSE),]
      monthly <- do.call(rbind,lapply(names(values),function(m)
        data.frame(method=m,time=d$time[d$te],tail(values[[m]],length(d$te)))))
      pairs <- paired_scores(values)
      save_table(scores,"scores");save_table(monthly,"monthly");save_table(pairs,"paired")
    }
    diagnostics <- do.call(rbind,checks)
    group_stats <- do.call(rbind,group_scores)
    ranges <- group_ranges(group_pairs,W)
    save_table(diagnostics,"sampling");save_table(group_stats,"groups");save_table(ranges,"group-ranges")
  }
  write_html(file.path(target,"index.html"),profile,panel,d,status,scores,pairs,diagnostics,group_stats,ranges)
  message("Report saved under ",target)
  all(complete)
}
result <- vapply(panels,panel_report,TRUE)
if(!all(result))stop("Incomplete panel reports. See jobs.csv before interpreting any available scores.")
