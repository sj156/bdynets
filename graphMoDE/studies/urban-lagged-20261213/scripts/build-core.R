# Compile repository native sources into a new external directory. No install.
args <- commandArgs(TRUE); stopifnot(length(args)==2L)
study <- normalizePath(args[1]); out <- args[2]
stopifnot(!file.exists(out),dir.create(out,recursive=TRUE))
repo <- normalizePath(file.path(study,"../../.."))
stopifnot(file.copy(file.path(repo,"bdynets/src"),out,recursive=TRUE),
          file.copy(file.path(repo,"bdynets/inst"),out,recursive=TRUE))
setwd(file.path(out,"src"))
rcpp <- system.file("include",package="Rcpp");stopifnot(nzchar(rcpp))
Sys.setenv(PKG_CPPFLAGS=paste0('-I',shQuote(rcpp)))
files <- list.files(pattern="[.](cpp|c)$")
status <- system2(file.path(R.home("bin"),"R"),c("CMD","SHLIB","-o",paste0("bdynets",.Platform$dynlib.ext),shQuote(files)))
stopifnot(status==0L)
cat(normalizePath(paste0("bdynets",.Platform$dynlib.ext)),"\n")
