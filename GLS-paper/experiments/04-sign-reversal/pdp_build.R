# Rscript pdp_build.R CXX PATH_TO_OUTPUT/provenance/pdp_native
source_file_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(gsub("~+~", " ", source_file_arg, fixed=TRUE))), "study_io.R"))
args <- commandArgs(TRUE)
options(timeout = max(300, getOption("timeout")))
if (length(args) > 2L) stop("Usage: pdp_build.R [c++ compiler] [output executable]")
project <- dirname(normalizePath(gsub("~+~", " ", source_file_arg, fixed=TRUE), mustWork=TRUE))
is_windows <- .Platform$OS.type=="windows"
cxx <- if(length(args)) args[1] else Sys.getenv("CXX17",unset="g++")
if(!file.exists(cxx)) cxx <- unname(Sys.which(cxx))
if(!nzchar(cxx)||!file.exists(cxx)) stop("Supply a C++17 compiler path as argument 1")
cxx <- normalizePath(cxx)
if (length(args) == 2L) {
  out <- args[2L]
} else {
  study_output <- Sys.getenv("GLS_REVERSAL_OUTPUT")
  if (!nzchar(study_output)) stop("Supply the output executable or set GLS_REVERSAL_OUTPUT")
  out <- file.path(study_output,"provenance",if(is_windows) "pdp_native.exe" else "pdp_native")
}
dir.create(dirname(out),recursive=TRUE,showWarnings=FALSE)
out <- file.path(normalizePath(dirname(out)),basename(out))
root <- dirname(out)
pkg <- file.path(root,"glmnet_5.2.tar.gz")
expected <- "5a3e4ce2ca463484e78c484a2cc4a7db8d079bc980f91aaae647694d3adb4fdf"
if (!file.exists(pkg)) {
  urls <- paste0("https://cran.r-project.org/src/contrib/",
                 c("glmnet_5.2.tar.gz","Archive/glmnet/glmnet_5.2.tar.gz"))
  dest <- tempfile(tmpdir = root)
  for(url in urls) {
    ok <- tryCatch(utils::download.file(url,dest,mode="wb")==0,error=function(e)FALSE)
    if(ok && identical(study_sha256(dest), expected)) {
      stopifnot(file.rename(dest, pkg))
      break
    }
  }
  if (file.exists(dest)) unlink(dest)
}
if (!file.exists(pkg) || !identical(study_sha256(pkg), expected))
  stop("Missing or incompatible glmnet 5.2 source archive in ", root)
eigen <- system.file("include",package="RcppEigen",mustWork=TRUE)
if(!file.exists(file.path(eigen,"Eigen","Core"))) stop("Install RcppEigen headers")
stage <- tempfile("pdp-glmnet-")
dir.create(stage)
utils::untar(pkg,exdir=stage)
incl <- file.path(stage,"glmnet","src","glmnetpp","include")
stopifnot(file.exists(file.path(incl,"glmnetpp")))
Sys.setenv(PATH=paste(dirname(cxx),Sys.getenv("PATH"),sep=.Platform$path.sep))
flags <- c("-std=c++17","-O3","-Wno-ignored-attributes","-DNDEBUG","-DEIGEN_DONT_PARALLELIZE",
           paste0("-I",shQuote(incl)),paste0("-I",shQuote(eigen)),
           shQuote(file.path(project,"pdp_native.cpp")),"-o",shQuote(out))
if(is_windows) flags <- c(flags,"-static")
stopifnot(system2(cxx,flags)==0,file.exists(out))
eigen_version <- read.dcf(file.path(dirname(eigen), "DESCRIPTION"), fields="Version")[1L]
message("Built ",out," with RcppEigen ",eigen_version)
