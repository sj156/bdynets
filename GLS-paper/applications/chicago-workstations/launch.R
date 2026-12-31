# The entry points default to a plan and never install packages into a user library.
sha <- function(path) digest::digest(file=path,algo="sha256")
hash_text <- function(x) digest::digest(paste(x,collapse="\n"),algo="sha256",serialize=FALSE)
study_bayes <- c("gls","re")
study_neural <- c("mlp","stgcn","gwn")
study_refs <- c("seasonal","persistence")
study_counts <- c("pnar","pnar1-pool","pnar2-pool","pnar1-site","pnar2-site",
                  "ridge","lasso","own-pool","baseline-pool")
study_panels <- function(profile) switch(profile,smoke="smoke",pilot="reference",full="large")

study_budget <- function(profile) {
  # The number of forecasts in the last column is per chain.
  b <- switch(profile,smoke=c(4L,32L,16L,2L,8L,8L),pilot=c(4L,3200L,1600L,2L,100L,100L),
              full=c(8L,23000L,3000L,1L,100L,2000L),stop("Unknown profile."))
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

# Use path-independent fingerprints, including all inference code, but excluding
# logs, compiled objects, reports and third-party output folders.
study_sources <- function(root) {
  engine <- c("mac-mini.R","linux.R","launch.R","job.R","setup.R","diagnostics.R","metrics.R","stream.R",
    "count/engine.R","neural/engine.R","neural/train.py","neural/architectures.py",
    "neural/gwn.py","bdynets/DESCRIPTION","bdynets/NAMESPACE")
  src <- unlist(lapply(c("bdynets/R","bdynets/src","bdynets/inst"),function(dir) {
    files <- list.files(file.path(root,dir),recursive=TRUE,
      pattern="\\.(r|R|cpp|h|hpp|c|f|f90|cc)$|^Makevars(\\.win)?$")
    if(length(files))file.path(dir,files)
  }),use.names=FALSE)
  paths <- sort(unique(c(engine,src)),method="radix")
  setNames(paste(paths,vapply(file.path(root,paths),sha,"",USE.NAMES=FALSE),sep="\t"),paths)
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
  hash_text(c("chicago-9023",code,profile,job,data_hash))

validate_panel <- function(a,data) {
  file <- file.path(data,a$file)
  stopifnot(a$app=="chicago",a$file==paste0(a$key,".rds"),sha(file)==a$sha256)
  d <- readRDS(file)
  k <- a$sites
  months <- as.character(seq(as.Date("2012-01-01"),by="month",length.out=72L))
  stopifnot(identical(d$name,a$name),d$app==a$app,k==switch(a$key,smoke=12L,reference=192L,large=552L),
            identical(d$time,months),identical(d$tr,1:48),identical(d$te,61:72),
            identical(dim(d$Y),c(72L,k)),all(is.finite(d$Y)),all(d$Y>=0 & d$Y==floor(d$Y)),
            all(d$quality[d$te,]==d$mask),all(d$mask),sum(d$mask)==a$valid,
            all(dim(d$mask)==c(12,k)),all(dim(d$graph$A)==c(k,k)),
            all(d$graph$A==t(d$graph$A)),!anyDuplicated(colnames(d$Y)),
            nrow(d$pairs)==a$terms,all(d$pairs$lag%in%1:2),
            identical(names(d$lag_counts),c("1","2")),a$lags=="1/2",
            max(abs(d$Q[,"trend"]-(pmin(seq_len(72),48)-18)/18))<1e-12,
            abs(mean(d$history[d$tr,]))<1e-10)
  for(h in 1:2)stopifnot(all(d$lag_counts[[h]][(h+1):72,]==d$Y[1:(72-h),]))
  season <- t(vapply(d$te,function(t)colMeans(d$Y[t-1:12,,drop=FALSE]),numeric(k)))
  shift <- d$history[d$te,]-log1p(season)
  stopifnot(max(abs(season-d$seasonal))<1e-10,max(abs(shift-mean(shift)))<1e-10)
  invisible(TRUE)
}

study_plan <- function(root,profile,panels=study_panels(profile),methods="default",
                       host,data=file.path(root,"data")) {
  stopifnot(length(profile)==1L,profile%in%c("smoke","pilot","full"),
            length(host)==1L,host%in%c("mac-mini","linux"))
  if(!requireNamespace("digest",quietly=TRUE))stop("Install the R package digest to check the bundle.")
  frozen <- file.path(root,"data","manifest.csv")
  if(sha(file.path(data,"manifest.csv"))!=sha(frozen))stop("Panel manifest differs from the release.")
  manifest <- read.csv(frozen,stringsAsFactors=FALSE)
  if(is.null(panels))panels <- study_panels(profile)
  allowed <- switch(profile,smoke="smoke",pilot="reference",full=c("reference","large"))
  if(!length(panels)||anyDuplicated(panels)||!all(panels%in%allowed))
    stop("For --profile=",profile," choose --panels=",paste(allowed,collapse=","))
  available <- if(host=="mac-mini")c("gls",study_refs,study_counts) else c("re",study_neural)
  if(is.null(methods)||identical(methods,"default"))methods <- available
  if(!length(methods)||anyDuplicated(methods)||!all(methods%in%available))
    stop("For ",host," choose --methods from ",paste(available,collapse=","))
  stopifnot(!anyDuplicated(manifest$key),all(panels%in%manifest$key))
  sources <- study_sources(root)
  budget <- study_budget(profile)
  rows <- do.call(rbind,lapply(panels,function(panel) {
    a <- manifest[manifest$key==panel,]
    validate_panel(a,data)
    do.call(rbind,lapply(methods,function(m){
      bayes <- m%in%study_bayes
      seed <- if(m%in%study_neural)20260911L+seq_len(if(profile=="full")3L else 1L)-1L else
        switch(panel,smoke=980000L,reference=984000L,large=985000L)
      jobs <- paste(panel,m,seed,sep="_")
      keys <- study_keys(sources,m)
      code <- keys$code
      signature <- vapply(jobs,function(j)study_signature(code,profile,j,a$sha256),"",USE.NAMES=FALSE)
      data.frame(app="chicago",panel,method=m,profile,seed,sha256=a$sha256,job=jobs,
        name=a$name,sites=a$sites,origins=a$origins,valid=a$valid,terms=a$terms,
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
              identical(length(p$chunks)>0L,a$profile=="full"))
    if(length(p$chunks))verify_chunks(p,folder)
  }
  res
}

# Copy portable, verified records only. The receipt is published last.
collect_job <- function(a,folder,target) {
  if(!dir.exists(target))dir.create(target,recursive=TRUE,showWarnings=FALSE)
  if(file.exists(file.path(target,"receipt.rds"))){
    existing <- read_result(a,target)
    if(!identical(sha(file.path(folder,"result.rds")),sha(file.path(target,"result.rds"))))
      stop("This portable output already has another verified result for ",a$job)
    return(invisible(existing$row))
  }
  if(a$profile=="full" && a$method%in%study_bayes)
    collect_chunks(read_result(a,folder)$result$prediction,folder,target)
  for(name in c("config.rds","result.rds","receipt.rds")) {
    src <- file.path(folder,name); dest <- file.path(target,name)
    if(file.exists(dest)){
      if(!identical(sha(src),sha(dest)))stop("Conflicting portable file ",dest)
    } else {
      tmp <- tempfile(".copy-",target)
      stopifnot(file.copy(src,tmp),identical(sha(src),sha(tmp)),file.rename(tmp,dest))
    }
  }
  invisible(read_result(a,target)$row)
}

study_thread_vars <- c("OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OPENBLAS_NUM_THREADS",
                      "MKL_NUM_THREADS","NUMEXPR_NUM_THREADS","BLIS_NUM_THREADS","BDYNETS_NEURAL_THREADS")
study_threads <- function() {
  do.call(Sys.setenv,as.list(setNames(rep("1",length(study_thread_vars)),study_thread_vars)))
}

study_entry <- function(host,root,args) {
  # Unix chain workers fork. Set BLAS limits before their parent's R startup.
  if("--action=run"%in%args && any(Sys.getenv(study_thread_vars)!="1")) {
    if(Sys.getenv("CHICAGO_REEXEC")=="yes")stop("R startup reset the single-thread environment.")
    study_threads()
    Sys.setenv(CHICAGO_REEXEC="yes")
    script <- file.path(root,paste0(host,".R"))
    code <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(script),shQuote(args)))
    quit(save="no",status=code)
  }
  study_main(host,root,args)
}

study_main <- function(host,root,args) {
  study_threads()
  if(any(!grepl("^--(action|profile|panels|methods|cores|data-root|output)=.+$",args)))
    stop("Use --action=plan|run|report|collect, --profile=smoke|pilot|full, --panels=..., --methods=..., --cores=N, --output=..., --data-root=...")
  getarg <- function(key,def) {
    prefix <- paste0("--",key,"=")
    x <- args[startsWith(args,prefix)]
    if(length(x)>1L)stop("Repeated flag ",prefix)
    if(length(x))substring(x,nchar(prefix)+1L) else def
  }
  action <- getarg("action","plan")
  profile <- getarg("profile","smoke")
  limit <- study_budget(profile)$chains
  cores <- as.numeric(getarg("cores",as.character(limit)))
  stopifnot(action%in%c("plan","run","report","collect"),profile%in%c("smoke","pilot","full"),
            is.finite(cores),cores>=1,cores<=limit,cores==as.integer(cores))
  cores <- as.integer(cores)
  out <- path.expand(getarg("output",file.path("~","bdynets-chicago-9023",paste0(host,"-8chains"))))
  data <- normalizePath(path.expand(getarg("data-root",file.path(root,"data"))),mustWork=TRUE)
  panels <- strsplit(getarg("panels",study_panels(profile)),",",fixed=TRUE)[[1]]
  methods <- strsplit(getarg("methods","default"),",",fixed=TRUE)[[1]]
  plan <- study_plan(root,profile,panels,methods,host,data)
  if(profile=="full" && any(plan$method%in%study_bayes) && cores!=limit)
    stop("Full Bayesian jobs require --cores=",limit," for one worker per chain.")
  cat(host,profile,nrow(plan),"jobs in",out,"\n")
  print(plan[c("panel","sites","method","seed","chains","iterations","warmup","thin","retained","checkpoint","forecasts")],row.names=FALSE)
  cat("Forecasts use all 12 months of 2017. Trend fixed after December 2015. Library build 0.3.0.9023.\n")
  cat("Retained draws are per chain. Forecast draws are totals across chains.\n")
  if(action=="plan"){
    cat("Plan only. Input hashes and panel structure verified. No model launched.\n")
    return(invisible(plan))
  }
  if(action=="run")dir.create(out,recursive=TRUE,showWarnings=FALSE)
  out <- normalizePath(out,mustWork=TRUE)
  if(action=="run" && !requireNamespace("filelock",quietly=TRUE))stop("Install filelock first.")
  if(action=="run" && any(plan$method%in%study_bayes)) {
    source(file.path(root,"setup.R"),local=TRUE)
    ensure_study_library(root,out)
    stopifnot(as.character(packageVersion("bdynets"))=="0.3.0.9023")
  }
  source(file.path(root,"stream.R"),local=environment(read_result))
  source(file.path(root,"metrics.R"),local=TRUE)
  source(file.path(root,"count/engine.R"),local=TRUE)
  source(file.path(root,"neural/engine.R"),local=TRUE)
  source(file.path(root,"job.R"),local=TRUE)
  source(file.path(root,"diagnostics.R"),local=TRUE)
  records <- lapply(seq_len(nrow(plan)),function(i) {
    a <- plan[i,]; folder <- file.path(out,profile,a$job)
    result <- tryCatch({
      row <- run_one(a,folder)
      if(action=="collect" && row$status%in%c("ok","warning"))
        collect_job(a,folder,file.path(out,profile,"portable",profile,a$job))
      row
    },error=function(e)blank(a,"failed",conditionMessage(e)))
    cat(format(Sys.time()),a$job,result$status,result$note,"\n")
    gc(verbose=FALSE)
    result
  })
  df <- do.call(rbind,records)
  if(action%in%c("report","collect")) {
    target <- if(action=="report")file.path(out,profile,"reports") else file.path(out,profile,"portable",profile)
    dir.create(target,showWarnings=FALSE,recursive=TRUE)
    write.csv(df,file.path(target,paste0(host,"-quick-scores.csv")),row.names=FALSE)
    cat("Quick scores omit full Bayesian distributional metrics. Use report.R for integrated scores and paired comparisons.\n")
    if(action=="collect")cat("Portable results root",dirname(target),"\n")
  }
  print(table(df$status))
  if(any(df$status=="failed"))stop("Failed jobs recorded above. Resolve before interpretation.")
  if(action=="collect" && any(df$status=="pending"))stop("Incomplete plan. Only finished jobs were copied.")
  invisible(df)
}
