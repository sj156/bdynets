# Independent samplers can run together. All downstream work stays sequential.
sha <- function(path) digest::digest(file=path,algo="sha256")
hash_text <- function(x) digest::digest(paste(x,collapse="\n"),algo="sha256",serialize=FALSE)
study_bayes <- c("gls","re","nb-gls","nb-re")
study_hosts <- c("run-divvy","run-pems","chicago-nb")
study_panels <- function(host,profile) switch(host,
  "run-divvy"="divvy",
  "run-pems"=if(profile=="smoke")"pems" else "pemsFull",
  "chicago-nb"=if(profile=="smoke")"smoke" else "large",
  stop("Unknown application"))
study_budget <- function(profile) {
  b <- switch(profile,smoke=c(4L,32L,16L,1L,8L,4L),full=c(8L,23000L,3000L,1L,100L,2000L),
              stop("Choose --profile=smoke or --profile=full"))
  as.list(setNames(b,c("chains","iterations","warmup","thin","checkpoint","forecasts")))
}
study_forecast_ids <- function(a) {
  n <- (a$iterations-a$warmup)%/%a$thin
  size <- a$forecasts%/%a$chains
  stopifnot(n>0L,size>0L,size<=n,size*a$chains==a$forecasts)
  pick <- as.integer(ceiling((seq_len(size)-.5)*n/size))
  ids <- as.integer(outer(pick,(seq_len(a$chains)-1L)*n,"+"))
  stopifnot(all(tabulate((ids-1L)%/%n+1L,a$chains)==size),!anyDuplicated(ids))
  ids
}

study_sources <- function(root) {
  files <- c("engine/bdynets-0.3.0.9023.tar.gz","launch.R","setup.R","job.R","stream.R",
             "diagnostics.R","metrics.R","competitors.R","count/engine.R","neural/engine.R",
             "neural/train.py","neural/architectures.py","neural/gwn.py")
  digest <- vapply(file.path(root,files),sha,"",USE.NAMES=FALSE)
  stopifnot(digest[1L]=="bcd9ef7d9684091a6a62004a6590bf6e8cf573cf043214ac999c7bfb010efcb2")
  setNames(paste(files,digest,sep="\t"),files)
}

# Fit keys exclude downstream implementations and unrelated competitors.
# Stage caches also verify the actual ordered draw or forecast hashes.
study_keys <- function(sources,m) {
  bayes <- m%in%study_bayes
  if(!bayes) {
    deps <- if(m%in%study_neural)startsWith(names(sources),"neural/") else
      if(m%in%study_refs)rep(FALSE,length(sources)) else names(sources)=="count/engine.R"
    code <- hash_text(sources[deps | names(sources)%in%c("launch.R","job.R","metrics.R","competitors.R")])
    return(list(code=code,fit=NA_character_,diagnostic=NA_character_,forecast=NA_character_,score=NA_character_))
  }
  fit <- hash_text(sources[!grepl("^(neural/|count/|competitors[.]|metrics[.]|diagnostics[.]|stream[.])",names(sources))])
  diagnostic <- hash_text(c(fit,sources[["diagnostics.R"]]))
  forecast <- hash_text(c(fit,sources[["stream.R"]]))
  score <- hash_text(c(forecast,sources[["metrics.R"]]))
  list(code=hash_text(c(fit,diagnostic,forecast,score)),fit=fit,diagnostic=diagnostic,
       forecast=forecast,score=score)
}
study_code <- function(root,method="gls")study_keys(study_sources(root),method)$code
study_signature <- function(code,profile,job,data_hash)
  hash_text(c("four-9023",code,profile,job,data_hash))

validate_panel <- function(a,data) {
  path <- file.path(data,a$file)
  stopifnot(a$file==paste0(a$key,".rds"),sha(path)==a$sha256)
  d <- readRDS(path)
  k <- a$sites
  n <- nrow(d$Y)
  offsets <- switch(d$app,divvy=c(1L,2L,3L,4L,8L,56L),pems=c(1L,480L),chicago=1:2)
  stopifnot(d$app==a$app,d$name==a$name,identical(d$tr,seq_len(a$train)),
            identical(d$te,seq.int(a$train+a$online+1L,n)),length(d$te)==a$origins,
            length(d$time)==n,!is.unsorted(d$time,strictly=TRUE),
            all(dim(d$Y)==c(n,k)),all(is.finite(d$Y)),all(d$Y>=0 & d$Y==floor(d$Y)),
            is.logical(d$mask),all(d$quality[d$te,,drop=FALSE]==d$mask),sum(d$mask)==a$valid,
            all(rowSums(d$mask)>0L),identical(dim(d$mask),dim(d$seasonal)),
            all(dim(d$mask)==c(a$origins,k)),all(dim(d$graph$A)==c(k,k)),
            length(colnames(d$Y))==k,!anyDuplicated(colnames(d$Y)),
            nrow(d$pairs)==a$terms,all(d$pairs$lag%in%offsets),
            identical(names(d$lag_counts),as.character(offsets)),a$lags==paste(offsets,collapse="/"),
            all(dim(d$Q)==c(n,a$calendar)),all(is.finite(d$Q)))
  allowed <- d$graph$A>0
  diag(allowed) <- TRUE
  stopifnot(nrow(d$pairs)==sum(allowed)*length(offsets),
            all(allowed[cbind(d$pairs$target,d$pairs$source)]),
            !anyDuplicated(d$pairs[c("target","source","lag")]))
  if(d$app=="divvy"){
    # Use the full physical clock across overnight and weekend gaps.
    clock <- as.numeric(as.POSIXct(d$time,tz="UTC"))
    stopifnot(!anyNA(clock),all(diff(clock)%%10800==0))
  }
  for(h in offsets) {
    x <- d$lag_counts[[as.character(h)]]
    stopifnot(identical(dim(x),dim(d$Y)),all(is.finite(x)),all(x>=0))
    prior <- if(d$app=="divvy"){
      match(clock-h*10800,clock)
    } else seq_len(n)-h
    ii <- which(prior>0L)
    stopifnot(all(prior[ii]<ii),all(x[ii,]==d$Y[prior[ii],]))
  }
  if(!is.null(d$history))stopifnot(identical(dim(d$Y),dim(d$history)),all(is.finite(d$history)),
                                   abs(mean(d$history[d$tr,]))<1e-10)
  if(a$app=="divvy") {
    # Only the summer 2026 panel is eligible, including for explicit --panels.
    dates <- seq(as.Date("2026-06-01"),as.Date("2026-08-31"),by="day")
    keep <- as.integer(format(dates,"%u"))<=5L &
            !as.character(dates)%in%c("2026-06-19","2026-07-03")
    expected <- paste(rep(dates[keep],each=8L),sprintf("%02d:00:00",seq(0,21,3)))
    month <- substr(expected,1L,7L)
    stopifnot(a$key=="divvy",d$name=="divvy",identical(d$time,expected),
              identical(d$tr[!d$tr%in%d$validation],1:248),
              identical(d$te,345:512),
              identical(d$tr,which(month<"2026-08")),identical(d$te,which(month=="2026-08")),
              identical(d$validation,which(expected>="2026-07-16" & month=="2026-07")),
              identical(d$validation,249:344),
              k==24L,all(d$quality),length(d$tr)==344L,length(d$te)==168L,sum(d$mask)==4032L)
    reference <- Reduce("+",lapply(1:5,function(j)d$Y[d$te-8L*j,,drop=FALSE]))/5
    stopifnot(all(d$seasonal==reference))
  }
  if(a$app=="chicago") {
    stopifnot(identical(d$time,as.character(seq(as.Date("2012-01-01"),by="month",length.out=72L))),
              identical(d$tr,1:48),identical(d$te,61:72),all(d$mask),
              max(abs(d$Q[,"trend"]-(pmin(seq_len(72),48)-18)/18))<1e-12)
    season <- t(vapply(d$te,function(t)colMeans(d$Y[t-1:12,,drop=FALSE]),numeric(k)))
    shift <- d$history[d$te,]-log1p(season)
    stopifnot(max(abs(season-d$seasonal))<1e-10,max(abs(shift-mean(shift)))<1e-10)
  }
  invisible(TRUE)
}

study_plan <- function(root,host,profile="full",panels=study_panels(host,profile),methods="default") {
  data <- file.path(root,"data")
  frozen <- file.path(data,"manifest.csv")
  stopifnot(host%in%study_hosts,sha(frozen)=="e793c2f9ca853a9abb02122030958fe5cfeac497011086d4a60599aea7d5fe6f")
  manifest <- read.csv(frozen,stringsAsFactors=FALSE)
  allowed <- study_panels(host,profile)
  if(!length(panels)||anyDuplicated(panels)||!all(panels%in%allowed))
    stop("Choose --panels from ",paste(allowed,collapse=","))
  sources <- study_sources(root)
  budget <- study_budget(profile)
  rows <- do.call(rbind,lapply(panels,function(panel){
    a <- manifest[manifest$key==panel,]
    validate_panel(a,data)
    bayes_set <- if(a$app=="chicago")c("nb-gls","nb-re") else study_bayes
    refs <- if(a$app!="chicago")c(study_refs,count_methods(a))
    neural <- if(a$app!="chicago")study_neural
    available <- c(bayes_set,refs,neural)
    default <- if(host=="run-divvy" && profile=="full")available else bayes_set
    selected <- if(length(methods)>1L)methods else switch(methods,default=default,
                all=available,counts=refs,neural=neural,methods)
    if(!length(selected)||anyDuplicated(selected)||!all(selected%in%available))
      stop("Choose --methods from ",paste(available,collapse=","))
    do.call(rbind,lapply(selected,function(m){
      bayes <- m%in%study_bayes
      seed <- if(m%in%study_neural)20260911L+seq_len(if(profile=="full")3L else 1L)-1L else
        switch(panel,smoke=980000L,large=985000L,divvy=830200L,pems=830300L,pemsFull=831000L)
      jobs <- paste(panel,m,seed,sep="_")
      keys <- study_keys(sources,m)
      code <- keys$code
      signature <- vapply(jobs,function(j)study_signature(code,profile,j,a$sha256),"",USE.NAMES=FALSE)
      data.frame(app=a$app,panel,method=m,profile,seed,sha256=a$sha256,job=jobs,
        name=a$name,sites=a$sites,origins=a$origins,valid=a$valid,terms=a$terms,train=a$train,calendar=a$calendar,
        chains=if(bayes)budget$chains else NA_integer_,iterations=if(bayes)budget$iterations else NA_integer_,
        warmup=if(bayes)budget$warmup else NA_integer_,thin=if(bayes)budget$thin else NA_integer_,
        checkpoint=if(bayes)budget$checkpoint else NA_integer_,
        retained=if(bayes)(budget$iterations-budget$warmup)%/%budget$thin else NA_integer_,
        forecasts=if(bayes)budget$chains*budget$forecasts else NA_integer_,code,signature,
        fit_key=keys$fit,diagnostic_key=keys$diagnostic,forecast_key=keys$forecast,
        score_key=keys$score,stringsAsFactors=FALSE)
    }))
  }))
  rownames(rows) <- NULL
  stopifnot(!anyDuplicated(rows$job))
  rows
}
read_result <- function(a,folder) {
  path <- file.path(folder,"result.rds")
  rc <- readRDS(file.path(folder,"receipt.rds"))
  if(!identical(rc$signature,a$signature)||!identical(rc$digest,sha(path)))
    stop("Result hash or source signature mismatch in ",folder)
  res <- readRDS(path)
  stopifnot(identical(res$signature,a$signature),identical(rc$row,res$row))
  for(k in c("panel","profile","method","seed","app")) stopifnot(identical(res$row[[k]],a[[k]]))
  if(a$method%in%study_bayes) {
    p <- res$result$prediction
    stopifnot(identical(as.integer(p$draws),study_forecast_ids(a)),
              length(p$chunks)>0L)
    if(length(p$chunks))verify_chunks(p,folder)
  }
  res
}
study_thread_vars <- c("OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OPENBLAS_NUM_THREADS",
                      "MKL_NUM_THREADS","NUMEXPR_NUM_THREADS","BLIS_NUM_THREADS","BDYNETS_NEURAL_THREADS")
study_threads <- function() {
  do.call(Sys.setenv,as.list(setNames(rep("1",length(study_thread_vars)),study_thread_vars)))
}

study_entry <- function(host,root,args) {
  # Unix chain workers fork. Set BLAS limits before their parent's R startup.
  if("--action=run"%in%args && any(Sys.getenv(study_thread_vars)!="1")) {
    if(Sys.getenv("FOUR_REEXEC")=="yes")stop("R startup reset the single-thread environment.")
    study_threads()
    Sys.setenv(FOUR_REEXEC="yes")
    script <- file.path(root,paste0(host,".R"))
    code <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(script),shQuote(args)))
    quit(save="no",status=code)
  }
  study_main(host,root,args)
}

# detectCores(logical=FALSE) counts logical CPUs on Linux. Count distinct
# package/core pairs among CPUs available to this process when possible.
study_host_cores <- function() {
  n <- suppressWarnings(parallel::detectCores(logical=FALSE))
  if(Sys.info()[["sysname"]]=="Linux"){
    ids <- tryCatch(parallel::mcaffinity(),error=function(e)NULL)
    if(length(ids)){
      # R numbers CPUs from one. Linux sysfs starts at zero.
      topology <- sprintf("/sys/devices/system/cpu/cpu%d/topology",ids-1L)
      paths <- file.path(topology,"thread_siblings_list")
      if(all(file.access(paths,4L)==0L)){
        siblings <- tryCatch(vapply(paths,readLines,character(1L),n=1L,warn=FALSE),
                             error=function(e)NULL)
        if(length(siblings)==length(ids) && all(nzchar(siblings)))
          return(length(unique(siblings)))
      }
      return(length(ids))
    }
  }
  n
}

study_available <- function(physical=study_host_cores()) {
  quota <- suppressWarnings(as.integer(Sys.getenv(c("SLURM_CPUS_PER_TASK","SLURM_CPUS_ON_NODE",
                              "NSLOTS","PBS_NP","LSB_DJOB_NUMPROC","MC_CORES"))))
  check <- tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_"))
  if(nzchar(check) && check!="false")quota <- c(quota,2L)
  if(file.exists("/sys/fs/cgroup/cpu.max")){
    line <- tryCatch(readLines("/sys/fs/cgroup/cpu.max",n=1L),error=function(e)"")
    values <- suppressWarnings(as.numeric(strsplit(line," +")[[1L]]))
    if(length(values)==2L && all(is.finite(values)) && min(values)>0)
      quota <- c(quota,max(1L,floor(values[1L]/values[2L])))
  }
  if(Sys.info()[["sysname"]]=="Linux" && requireNamespace("parallelly",quietly=TRUE)){
    # Restrict to OS limits. BLAS environment variables are one per worker.
    methods <- c("/proc/self/status","cgroups.cpuset","cgroups.cpuquota",
                 "cgroups2.cpuset.cpus.effective","cgroups2.cpu.max")
    quota <- c(quota,parallelly::availableCores(methods=methods,which="all"))
  }
  limits <- c(physical,quota)
  limits <- limits[is.finite(limits) & limits>=1L]
  if(length(limits))as.integer(min(limits)) else 1L
}

# Allow one sampler for each group of eight on evenly divisible allocations.
# --cores controls a single method only, including its post-processing phases.
study_batches <- function(plan,available) {
  unit <- study_budget("full")$chains
  width <- if(available%%unit==0L)max(1L,available%/%unit) else 1L
  batches <- list()
  i <- 1L
  while(i<=nrow(plan)) {
    last <- i
    if(plan$method[i]%in%study_bayes)
      while(last<nrow(plan) && last-i+1L<width && plan$method[last+1L]%in%study_bayes)
        last <- last+1L
    batches[[length(batches)+1L]] <- i:last
    i <- last+1L
  }
  batches
}

# The package intentionally serializes nested forks. Use a local R session
# per method so each sampler can start its own chain processes.
study_sample_worker <- function(task,root,data,paths,heap,cores) {
  .libPaths(paths)
  if(is.finite(heap))mem.maxVSize(heap)
  stopifnot(identical(normalizePath(find.package("bdynets")),file.path(paths[1L],"bdynets")))
  source(file.path(root,"launch.R"),local=TRUE)
  source(file.path(root,"job.R"),local=TRUE)
  study_threads()
  action <- "run"
  profile <- task$a$profile
  run_one(task$a,task$folder,sample_only=TRUE)
}

study_fit_batch <- function(plan,root,data,out,cores) {
  stopifnot(nrow(plan)>1L,all(plan$method%in%study_bayes),!anyDuplicated(plan$job))
  tasks <- lapply(seq_len(nrow(plan)),function(i)
    list(a=plan[i,],folder=file.path(out,plan$profile[i],plan$job[i])))
  heap <- if(exists("mem.maxVSize",mode="function"))mem.maxVSize() else Inf
  memory_check()
  message("Sampling ",paste(plan$method,collapse=" and ")," together, ",plan$chains[1]," chains each.")
  pool <- parallel::makePSOCKcluster(nrow(plan),rscript_args="--vanilla",outfile="",useXDR=FALSE)
  on.exit(parallel::stopCluster(pool))
  result <- parallel::clusterApply(pool,tasks,study_sample_worker,
                                   root=root,data=data,paths=.libPaths(),heap=heap,cores=cores)
  pids <- unlist(lapply(result,"[[","pids"),use.names=FALSE)
  stopifnot(length(pids)==sum(plan$chains),length(unique(pids))==sum(pmin(plan$chains,cores)))
  message("Verified ",length(unique(pids))," distinct chain workers. Processing models sequentially.")
  result
}

study_main <- function(host,root,args) {
  study_threads()
  if(any(!grepl("^--(action|profile|panels|methods|cores|output)=.+$",args))||anyDuplicated(sub("=.*","",args)))
    stop("Use --action=plan|check|run|report --profile=smoke|full --panels=... --methods=... --cores=N --output=...")
  getarg <- function(key,def) {
    prefix <- paste0("--",key,"=")
    x <- args[startsWith(args,prefix)]
    if(length(x))substring(x,nchar(prefix)+1L) else def
  }
  action <- getarg("action","plan")
  profile <- getarg("profile","full")
  limit <- study_budget(profile)$chains
  requested <- as.numeric(getarg("cores",as.character(limit)))
  stopifnot(action%in%c("plan","check","run","report"),
            is.finite(requested),requested>=1,requested<=.Machine$integer.max,requested==floor(requested))
  available <- study_available()
  cores <- min(as.integer(requested),available)
  directory <- if(host=="run-divvy")"divvy-summer-workdays" else host
  out <- path.expand(getarg("output",file.path("~","bdynets-four-9023",paste0(directory,"-8chains"))))
  data <- file.path(root,"data")
  panels <- strsplit(getarg("panels",paste(study_panels(host,profile),collapse=",")),",",fixed=TRUE)[[1]]
  methods <- strsplit(getarg("methods","default"),",",fixed=TRUE)[[1]]
  plan <- study_plan(root,host,profile,panels,methods)
  bayesian <- any(plan$method%in%study_bayes)
  batches <- study_batches(plan,available)
  cat(host,profile,nrow(plan),"jobs in",out,"\n")
  cat("Available cores",available,"| per-method worker limit",cores,"| requested",requested,"\n")
  if(bayesian){
    fits <- Filter(function(b)plan$method[b[1L]]%in%study_bayes,batches)
    layout <- vapply(fits,function(b)paste(plan$method[b],collapse=" + "),"")
    cat("Sampling order is ",paste(layout,collapse=" then "),
        ". Post-processing runs one model at a time.\n",sep="")
  }
  if(host=="run-divvy")cat("Divvy workdays 2026: fit through July 15 (248 slots), validate July 16-31 (96), refit June-July (344), August rolling evaluation (168 slots, 4,032 route counts).\n")
  options(width=max(128L,getOption("width")))
  print(plan[c("panel","sites","method","seed","chains","iterations","warmup","thin","retained","checkpoint","forecasts")],row.names=FALSE)
  cat("Retained draws are per chain. Forecast draws are totals across chains. Build 0.3.0.9023.\n")
  if(action=="plan"){
    cat("Plan only. Source, data checksums, masks and lag alignment verified. No fit started.\n")
    return(invisible(plan))
  }
  if(action%in%c("run","check")){
    if(.Platform$OS.type!="unix")stop("Use macOS or Linux.")
    if(!requireNamespace("filelock",quietly=TRUE))stop("Install filelock first.")
    competitor_check(root,plan$method)
    dir.create(out,recursive=TRUE,showWarnings=FALSE)
    out <- normalizePath(out,mustWork=TRUE)
    if(file.access(out,2L)!=0L)stop("Cannot write ",out)
    if(bayesian){
      if(host=="run-divvy" && exists("mem.maxVSize",mode="function")){
        # This is an R vector heap limit per process, separate from the
        # draw buffer. It cannot impose a bound on native allocations.
        mem.maxVSize(min(2048,mem.maxVSize()))
        message("Divvy R vector heap limit per process (MiB): ",mem.maxVSize())
      }
      memory_check()
      source(file.path(root,"setup.R"),local=TRUE)
      ensure_study_library(root,out)
      required <- max(lengths(fits))*min(cores,limit)
      if(required>available || bdynets:::.agls_worker_count(required,required)!=required)
        stop("Insufficient cores for the scheduled chain workers. Check scheduler allocation.")
    }
    if(action=="run"){
      lock <- filelock::lock(file.path(out,"queue.lock"),timeout=0)
      if(is.null(lock))stop("Another launch already holds the output root.")
      on.exit(filelock::unlock(lock),add=TRUE)
    }
    if(profile=="full" && bayesian)storage_check(plan,out,check_only=TRUE)
    if(action=="check"){
      cat("Preflight completed without fitting.\n")
      return(invisible(plan))
    }
  }
  out <- normalizePath(out,mustWork=TRUE)
  source(file.path(root,"job.R"),local=TRUE)
  target <- file.path(out,profile,"reports")
  dir.create(target,showWarnings=FALSE,recursive=TRUE)
  summary <- tempfile(paste0(host,"-",format(Sys.time(),"%Y%m%d-%H%M%S"),"-"),tmpdir=target,fileext=".csv")
  cat("Scores and status",summary,"\n")
  records <- vector("list",nrow(plan))
  for(batch in batches) {
    jobs <- plan[batch,,drop=FALSE]
    sampled <- vector("list",length(batch))
    if(action=="run" && jobs$method[1L]%in%study_bayes){
      if(profile=="full")storage_check(jobs,out)
      receipts <- file.path(out,profile,jobs$job,"receipt.rds")
      pending <- which(!file.exists(receipts))
      if(length(pending)>1L)
        sampled[pending] <- study_fit_batch(jobs[pending,,drop=FALSE],root,data,out,cores)
    }
    for(i in batch) {
      a <- plan[i,]; folder <- file.path(out,profile,a$job)
      cat(format(Sys.time()),"Checking",a$job,"\n")
      result <- tryCatch(run_one(a,folder,sampled=sampled[[match(i,batch)]]),error=function(e)blank(a,"failed",conditionMessage(e)))
      cat(format(Sys.time()),a$job,result$status,result$note,"\n")
      records[[i]] <- result
      df <- do.call(rbind,records[seq_len(i)])
      tmp <- tempfile(".scores-",tmpdir=target)
      write.csv(df,tmp,row.names=FALSE)
      stopifnot(file.rename(tmp,summary))
      if(action=="run" && result$status=="failed")stop("Queue stopped. Correct the error and repeat the same command to resume.")
      gc(verbose=FALSE)
    }
  }
  print(table(df$status))
  if(any(df$status=="failed"))stop("Failed jobs recorded above. Resolve before interpretation.")
  invisible(df)
}

# Only run the additional hash pass when the conservative estimate might
# prevent a restart. Never credit an incomplete or unverified stage.
stage_credit <- function(a,folder) {
  zero <- c(fit=FALSE,forecast=FALSE)
  tryCatch({
    prior <- readRDS(file.path(folder,"config.rds"))$spec
    stopifnot(identical(prior$fit_key,a$fit_key),identical(prior$sha256,a$sha256),
              identical(prior$job,a$job),identical(prior$profile,a$profile))
    store <- file.path(folder,"chainstore")
    proof <- readRDS(file.path(folder,"fit.receipt"))
    states <- file.path(store,sprintf("chain-%04d",seq_len(a$chains)),
                        sprintf("state-%010d.rds",a$iterations))
    paths <- c(file.path(store,"run.rds"),states)
    stopifnot(identical(proof$key,study_signature(a$fit_key,a$profile,a$job,a$sha256)),
              all(file.exists(paths)),identical(proof$hash,unname(tools::md5sum(paths))))
    draw_dir <- readRDS(paths[1])$store$path
    for(j in seq_along(states)){
      state <- readRDS(states[j])
      z <- state$index
      chunks <- file.path(draw_dir,z$files)
      stopifnot(state$chain_id==j,state$iteration==a$iterations,z$n_saved==a$retained,
                sum(z$sizes)==a$retained,length(chunks)==length(z$sizes),
                all(file.exists(chunks)),identical(unname(tools::md5sum(chunks)),z$hashes))
    }
    forecast <- tryCatch({
      info <- readRDS(file.path(folder,"prediction.rds"))
      p <- info$index
      stopifnot(identical(info$key,study_signature(a$forecast_key,a$profile,a$job,a$sha256)),
                identical(info$hash,digest::digest(list(info$key,p),algo="sha256")),
                identical(p$draws,study_forecast_ids(a)))
      verify_chunks(p,folder)
      TRUE
    },error=function(e)FALSE)
    c(fit=TRUE,forecast=forecast)
  },error=function(e)zero)
}

storage_check <- function(plan,out,check_only=FALSE) {
  # Conservative size before compression. Retain all posterior values,
  # integer counts and double rates. Diagnostic and score scratch do not overlap.
  plan <- plan[plan$method%in%study_bayes,,drop=FALSE]
  complete <- vapply(seq_len(nrow(plan)),function(i){
    path <- file.path(out,plan$profile[i],plan$job[i],"receipt.rds")
    file.exists(path) && identical(readRDS(path)$signature,plan$signature[i])
  },TRUE)
  plan <- plan[!complete,,drop=FALSE]
  if(!nrow(plan))return(invisible(TRUE))
  bytes <- with(plan,{
    draws <- as.double(chains)*retained
    saved <- 8*draws*(3*terms+sites*(1+calendar)+train+60)
    pred <- 12*as.double(forecasts)*sites*origins+8*ceiling(forecasts/(20*chains))*sites*origins*(chains+2)
    scratch <- pmax(8*draws*(2*terms+30),8*as.double(forecasts)*(2*valid+origins))
    list(saved=saved,pred=pred,scratch=scratch)
  })
  required <- function() (sum(bytes$saved+bytes$pred)+max(bytes$scratch))/2^30
  estimate <- required()
  status <- system2("df",c("-Pk",shQuote(out)),stdout=TRUE,env="LC_ALL=C")
  fields <- strsplit(trimws(tail(status,1L)),"[[:space:]]+")[[1]]
  pos <- which(grepl("^[0-9]+%$",fields))[1L]
  free <- as.numeric(fields[pos-1L])/2^20
  if(length(free)!=1L||!is.finite(free))stop("Could not determine available disk space.")
  if(free<estimate+12) {
    for(i in seq_len(nrow(plan))){
      folder <- file.path(out,plan$profile[i],plan$job[i])
      if(!file.exists(file.path(folder,"fit.receipt")))next
      credit <- suppressWarnings(stage_credit(plan[i,],folder))
      if(credit["fit"])bytes$saved[i] <- 0
      if(credit["forecast"])bytes$pred[i] <- 0
    }
    estimate <- required()
  }
  cat(sprintf("Free %.1f GiB. Estimated %.1f GiB before compression for %d pending fit(s), including scratch.\n",
              free,estimate,nrow(plan)))
  if(check_only){
    if(free<estimate+12)message("Space is tight for the entire queue. The disk guard will recheck before each sampling batch.")
  } else if(free<estimate+12)stop("Insufficient free disk for the next sampling batch and a 12 GiB reserve. Resume after freeing space.")
  invisible(TRUE)
}

# Prevent starting another large phase under existing system pressure.
# On macOS the OS reports its own system-wide memory percentage. On Linux
# compare MemAvailable with MemTotal. The OS remains the source of truth.
memory_check <- function() {
  gc(verbose=FALSE)
  value <- NA_real_
  if(Sys.info()[["sysname"]]=="Darwin" && nzchar(Sys.which("memory_pressure"))) {
    x <- tryCatch(suppressWarnings(system2("memory_pressure","-Q",stdout=TRUE,stderr=TRUE)),
                  error=function(e)character())
    v <- grep("System-wide memory free percentage",x,value=TRUE)
    if(length(v)==1L)value <- suppressWarnings(as.numeric(sub("%.*","",sub(".*: *","",v))))
  } else if(file.exists("/proc/meminfo")){
    x <- readLines("/proc/meminfo",warn=FALSE)
    number <- function(field)as.numeric(strsplit(grep(field,x,value=TRUE)[1],"[[:space:]]+")[[1]][2])
    value <- 100*number("^MemAvailable:")/number("^MemTotal:")
  }
  if(is.finite(value)){
    message(sprintf("System memory indicator %.1f%%",value))
    if(value<15)stop("Low system memory. The queue stopped before the next phase. Resume when memory is available.")
  }
  invisible(value)
}
