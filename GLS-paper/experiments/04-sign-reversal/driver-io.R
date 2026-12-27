# Input and output hashes protect cached results independently of the scheduler.
s4_save <- function(value,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  bdynets::bdynets_atomic_write(path,function(tmp) saveRDS(value,tmp))
}
s4_hash <- function(paths) setNames(vapply(paths,function(p)
  digest::digest(file=p,algo="sha256"),character(1)),names(paths))
s4_lock <- function(path,wait=FALSE) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  lock <- filelock::lock(path,timeout=if(wait) Inf else 0)
  if(is.null(lock)) stop("Another process is using ",path)
  lock
}
s4_script <- function(config,name,args,log) {
  dir.create(dirname(log),recursive=TRUE,showWarnings=FALSE)
  r <- file.path(R.home("bin"),if(.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  status <- system2(r,c("--vanilla",shQuote(file.path(config$here,name)),vapply(as.character(args),shQuote,character(1))),
                    stdout=log,stderr=log)
  if(status!=0L) stop(name," failed; see ",log,"\n",paste(tail(readLines(log,warn=FALSE),6L),collapse="\n"))
}
s4_runtime <- function(config) {
  root <- find.package("bdynets")
  pkg <- list.files(file.path(root,c("R","libs")),recursive=TRUE,full.names=TRUE)
  scripts <- c(list.files(config$here,"[.](R|cpp)$",full.names=TRUE),
    list.files(file.path(dirname(config$here),"directed-grid","paired-panel","scripts"),"[.](R|c)$",full.names=TRUE),
    list.files(file.path(dirname(config$here),"01-graph-error"),"^neural-.*[.]R$",full.names=TRUE))
  experiments <- dirname(config$here)
  source(file.path(experiments,"results-layout.R"), local=TRUE)
  if (flat_results()) scripts <- c(scripts,file.path(experiments,"results-layout.R"))
  code <- layout_legacy_ids(s4_hash(sort(scripts)),experiments)
  list(R=R.version.string,platform=R.version$platform,
    package=as.character(utils::packageVersion("bdynets")),package_hashes=unname(s4_hash(pkg)),
    scripts=unname(code))
}
# Older records included two single-panel plotters in the script list.
# Accept only the reviewed before/after sets for this cleanup. All other
# identity fields (including the installed binary and mixed scorer) must match.
s4_identity_key <- function(id,here) {
  if (!is.list(id$runtime) || !is.character(id$runtime$scripts)) return(id)
  ids <- read.csv(file.path(dirname(here),"layout-source-ids.csv"),colClasses="character")
  sets <- ids[ids$source=="experiments/04-sign-reversal/script-set",]
  # Normalize the order for different system collations. Only normalize these
  # two known transitions (flat and split roots) when comparing records.
  key <- digest::digest(paste(sort(id$runtime$scripts,method="radix"),collapse=","),
                        algo="sha256",serialize=FALSE)
  i <- match(key,sets$current)
  if (!is.na(i)) key <- sets$previous[i]
  if (key %in% sets$previous) id$runtime$scripts <- list(script_set=key)
  id
}
s4_same_identity <- function(saved,current,here) {
  identical(saved,current) || identical(s4_identity_key(saved,here),s4_identity_key(current,here))
}
s4_stage <- function(config,case,method,work) {
  folder <- file.path(s4_records(case),method); dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  lock <- s4_lock(file.path(folder,"job.lock"));on.exit(filelock::unlock(lock))
  rep <- as.integer(sub("^rep-","",basename(s4_rep_parent(case))))
  identity <- list(runtime=config$runtime,profile=config$profile,method=method,replicate=rep,
    seed=switch(method,"adaptive-gls"=,gls=927114L+(rep-1L)*1009L,"sa-pgss"=20260912L+(rep-1L)*1009L,
      "graph-wavenet"=247000L+rep,NULL),compiler=if(method=="pdp") config$cxx,
    inputs=s4_hash(setNames(s4_inputs(case),c(s4_data_name(),"truth.rds"))),
    torch=if(method=="graph-wavenet") s4_neural_code(config)$study1_torch_runtime(),
    glmnet=if(method %in% c("poisson-lasso","pdp")) as.character(utils::packageVersion("glmnet")))
  if(method %in% c("gls","adaptive-gls")) {
    identity$backend <- "cpp"
    identity$count_model <- bdynets:::.gls_launcher_model()
    identity$selection <- bdynets:::.gls_launcher_selection()
    identity$sampling <- s4_chain_schedule(config$profile)
  }
  if(method=="adaptive-gls") identity$specification <- "adaptive-hierarchical-calendar-v3"
  path <- file.path(folder,"job.rds")
  if(file.exists(path)) {
    old <- readRDS(path)
    check <- unique(c(names(old$identity),names(identity)))
    if (isTRUE(config$family) && method=="gls" && identical(old$status,"complete"))
      check <- setdiff(check,"runtime")
    if(!s4_same_identity(old$identity[check],identity[check],config$here)) stop("Saved scientific settings differ: ",folder,"; use a new output.")
    if(old$status=="complete") {
      if(!identical(old$hashes,s4_hash(setNames(file.path(case,names(old$hashes)),names(old$hashes)))))
        stop("Cached outputs changed: ",folder)
      return(invisible(old))
    }
  }
  record <- list(identity=identity,status="running",started=Sys.time())
  s4_save(record,path)
  tryCatch({
    artifacts <- work()
    stopifnot(length(artifacts)>0L,all(file.exists(file.path(case,artifacts))))
    record$hashes <- s4_hash(setNames(file.path(case,artifacts),artifacts))
    record$status <- "complete"
    record$elapsed_seconds <- as.numeric(difftime(Sys.time(),record$started,units="secs"))
    s4_save(record,path)
  },error=function(e) {
    record$status <- "failed";record$error <- conditionMessage(e);s4_save(record,path);stop(e)
  })
}
