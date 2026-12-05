# All model execution is R or the retained native C++ PDP solver.
s4_neural_code <- function(config) {
  env <- new.env(parent=globalenv())
  for(name in c("neural-models.R","neural-training.R","neural-runtime.R"))
    sys.source(file.path(dirname(config$here),"01-graph-error",name),envir=env)
  env
}
s4_pdp_solver <- function(config) {
  folder <- file.path(config$output,"provenance")
  lock <- s4_lock(file.path(folder,"pdp-build.lock"),wait=TRUE);on.exit(filelock::unlock(lock))
  archive <- "changepoints_1.1.0.tar.gz"
  from <- file.path(config$data_root,"provenance",archive);to <- file.path(folder,archive)
  if(!file.exists(to)) stopifnot(file.copy(from,to))
  stopifnot(identical(unname(s4_hash(from)),unname(s4_hash(to))))
  solver <- file.path(folder,if(.Platform$OS.type=="windows") "pdp_native.exe" else "pdp_native")
  compiler <- if(file.exists(config$cxx)) config$cxx else unname(Sys.which(config$cxx))
  if(!nzchar(compiler)) stop("A C++17 compiler is required for PDP; supply --cxx=/path/to/g++.")
  key <- list(source=s4_hash(file.path(config$here,c("pdp_build.R","pdp_native.cpp"))),
    compiler=normalizePath(compiler),glmnet=as.character(utils::packageVersion("glmnet")),
    eigen=as.character(utils::packageVersion("RcppEigen")))
  record <- file.path(folder,"pdp-build.rds")
  if(file.exists(record)&&file.exists(solver)) {
    old<-readRDS(record)
    if(identical(old$key,key)&&identical(old$hash,unname(s4_hash(solver)))) return(solver)
  }
  s4_script(config,"pdp_build.R",c(compiler,solver),file.path(folder,"pdp-build.log"))
  s4_save(list(key=key,hash=unname(s4_hash(solver))),record)
  solver
}
s4_competitors <- function(config,case) {
  for(method in config$methods) s4_stage(config,case,method,function() {
    output <- file.path(s4_methods(case),method)
    log <- file.path(s4_records(case),method,"fit.log")
    if(method=="poisson-lasso") s4_script(config,"benchmark_lasso.R",case,log)
    if(method %in% c("pnar-1","pnar-2")) s4_script(config,"benchmark_pnar.R",
      c(s4_rep_parent(case),s4_case_id(case),sub("^pnar-","",method)),log)
    if(method=="sa-pgss") s4_script(config,"benchmark_sa_pgss.R",c(s4_rep_parent(case),"1",s4_case_id(case)),log)
    if(method=="pdp") s4_script(config,"pdp_benchmark.R",c(s4_pdp_solver(config),case),log)
    if(method=="graph-wavenet") {
      rep <- as.integer(sub("^rep-","",basename(s4_rep_parent(case))))
      s4_script(config,"benchmark_wavenet.R",c(case,config$profile,247000L+rep),log)
    }
    required <- if(method=="pdp") c("fit-audit.rds","training-structure.csv","retrospective-changepoints.csv",
      "native-pre.csv","native-post.csv","native-support.csv") else
      c("fit.rds","metrics.csv","test-mean.csv")
    if(method %in% c("pnar-1","pnar-2")) required<-c(required,"fit-checks.csv")
    if(method=="poisson-lasso") required<-c(required,"structural.csv")
    if(method=="graph-wavenet") required<-c(required,"graph-wavenet.json","graph-wavenet-weights.pt","input/Y.csv","input/A.csv")
    file.path(if(s4_flat()) method else file.path("methods",method),required)
  })
}
