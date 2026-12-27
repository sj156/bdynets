divvy_adaptive <- function(root, args, published_archive=FALSE) {
  key <- sub("^--([^=]+)=.*$", "\\1", args)
  opts <- setNames(sub("^--[^=]+=", "", args), key)
  get_opt <- function(k, default) if (k %in% key) opts[[k]] else default
  action <- get_opt("action","plan")
  if (action == "data") return(invisible(NULL))
  mode <- get_opt("profile","full")
  horizon <- get_opt("horizon","both")
  cores <- as.integer(get_opt("cores","10"))
  parent <- path.expand(get_opt("results-dir","~/bdynets-results"))
  root <- normalizePath(root)
  source(file.path(root,"../../results.R"),local=TRUE)
  src <- normalizePath(file.path(root,"../../../../bdynets"))
  source_files <- list.files(src, pattern="\\.(R|c|cpp|h|hpp)$", full.names=TRUE, recursive=TRUE)
  source_files <- c(file.path(src,c("DESCRIPTION","NAMESPACE","src/Makevars","src/Makevars.win")),
                    source_files[startsWith(source_files,file.path(src,"R/")) |
                                 startsWith(source_files,file.path(src,"src/")) |
                                 startsWith(source_files,file.path(src,"inst/include/"))])
  hash <- function(paths,base) setNames(unname(tools::md5sum(paths)),substring(paths,nchar(base)+2L))
  package_id <- hash(source_files,src)
  atomic <- function(obj,path) {
    tmp <- tempfile(tmpdir=dirname(path))
    on.exit(unlink(tmp))
    saveRDS(obj,tmp)
    stopifnot(file.rename(tmp,path))
  }
  lib <- file.path(parent,"divvy-summer","adaptive-R-library")
  stamp <- file.path(lib,"package-sources.rds")
  # The first formal fits used an archived package build. Keep its exact
  # compiled sampler when the source checkout has subsequently changed.
  use_pinned <- FALSE
  if (published_archive && file.exists(stamp)) {
    reference <- read.csv(file.path(root,"..","published-adaptive-library.csv"),stringsAsFactors=FALSE)
    original <- reference$md5[reference$path=="package-sources.rds"]
    use_pinned <- identical(unname(tools::md5sum(stamp)),original) || !identical(readRDS(stamp),package_id)
  }
  verify_pinned <- function() {
    actual <- unname(tools::md5sum(file.path(lib,reference$path)))
    if (!identical(actual,reference$md5)) stop("Archived adaptive Divvy library is missing or changed: ",lib)
    readRDS(stamp)
  }
  if (use_pinned) package_id <- verify_pinned()
  rscript <- file.path(R.home("bin"), "Rscript")
  generic <- c("adaptive/fit.R","design.R","glss.R","annual-data.R","retrospective.R",
    "divvy-summer-common-inputs.zip","divvy-24-od-202511-202610-workdays.zip","october-lag-history.csv")
  tasks <- c(if (horizon != "24h") c("one-step","annual"), if (horizon != "one-step") "24h")
  summer <- function(task) file.path(parent, if(task=="24h") "divvy-summer-24h" else "divvy-summer")
  for (task in tasks) {
    out <- summer(task)
    dir <- divvy_fit_path(out,"adaptive_gls",task=="annual")
    files <- file.path(root,c(generic, if(task=="24h") c("24h/glss.R","24h/data.R")))
    identity <- list(model="adaptive-hierarchical-calendar-v3", profile=mode, task=task,
                     count_model=bdynets:::.gls_launcher_model(), selection=bdynets:::.gls_launcher_selection(),
                     package_sources=package_id, data_and_code=hash(files,root))
    config <- file.path(dir,"configuration.rds")
    done <- file.path(dir,"complete.rds")
    required <- c("fit.rds","GLSS-diagnostics.csv","chain-workers.csv",
        if(task=="annual") c("neighbor-effects.csv","smoothed-theta.csv","projection-path.csv") else
          c("august-forecasts.csv","GLSS-distribution.rds"))
    if (file.exists(config) && !identical(identity,readRDS(config))) stop("Adaptive Divvy configuration changed: ",dir)
    if (file.exists(done)) {
      if (!file.exists(config) || !all(file.exists(file.path(dir,required))) ||
          !identical(readRDS(done), hash(file.path(dir,required),dir))) stop("Invalid completed adaptive fit: ",dir)
      message("Verified adaptive ",task," fit: ",dir)
      next
    }
    message("Pending adaptive ",task," fit: 10 chains in parallel; ",dir)
    if (action == "report") stop("Adaptive fit has not completed: ",dir)
    if (action == "plan") {
      if (cores < 10L) message("Run requires --cores=10 or greater for this pending adaptive fit.")
      next
    }
    if (cores < 10L) stop("Adaptive Divvy fits require --cores=10 or greater for ten concurrent chains.")
    dir.create(dir,recursive=TRUE,showWarnings=FALSE)
    lock <- filelock::lock(file.path(dir,"stage.lock"),timeout=0)
    if (is.null(lock)) stop("Another launcher owns ",dir)
    tryCatch({
      if (!file.exists(config)) atomic(identity,config)
      dir.create(lib,recursive=TRUE,showWarnings=FALSE)
      install_lock <- filelock::lock(file.path(lib,"install.lock"),timeout=Inf)
      tryCatch({
        if (use_pinned) {
          # Recheck under the install lock before each fit, including long runs.
          stopifnot(identical(verify_pinned(),package_id))
        } else if (!file.exists(stamp) || !identical(readRDS(stamp),package_id) ||
            !file.exists(file.path(lib,"bdynets","DESCRIPTION"))) {
          # Build from a local copy. R CMD INSTALL can create temporary objects in src/.
          building <- tempfile("divvy-package-")
          dir.create(building)
          if (!file.copy(src,building,recursive=TRUE)) stop("Could not stage adaptive bdynets")
          code <- system2(file.path(R.home("bin"),"R"),shQuote(c("CMD","INSTALL","--preclean",
              paste0("--library=",lib),file.path(building,"bdynets"))))
          if (code != 0L) stop("Adaptive bdynets installation failed.")
          atomic(package_id,stamp)
        }
      }, finally=filelock::unlock(install_lock))
      prev <- setwd(dir)
      tryCatch({
        runner <- file.path(root,if(task=="24h") "24h/glss.R" else "glss.R")
        settings <- c("OMP_NUM_THREADS=1","OPENBLAS_NUM_THREADS=1",
          "VECLIB_MAXIMUM_THREADS=1","MKL_NUM_THREADS=1",
          paste0("R_LIBS=", shQuote(paste(c(lib,.libPaths()),collapse=.Platform$path.sep))))
        code <- system2(rscript,shQuote(c("--vanilla",runner,root,task,mode,"10","adaptive")),env=settings,
                        stdout="fit.log",stderr="fit.log")
        if (code != 0L) stop("Adaptive ",task," fit failed; see ",file.path(dir,"fit.log"))
      }, finally=setwd(prev))
      paths <- file.path(dir,required)
      workers <- read.csv(file.path(dir,"chain-workers.csv"))
      stopifnot(all(file.exists(paths)),all(file.size(paths)>0),identical(workers$chain,1:10),
                length(unique(workers$sampler_pid))==10L)
      atomic(hash(paths,dir),done)
    }, finally=filelock::unlock(lock))
  }
  if (action %in% c("report","run")) for (out in unique(vapply(tasks,summer,""))) {
    code <- system2(rscript,shQuote(c(file.path(root,"score.R"),root,out,"adaptive")))
    if (code != 0L) stop("Adaptive forecast scoring failed: ",out)
  }
}
