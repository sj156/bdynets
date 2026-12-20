# Run with Rscript --vanilla GLS-paper/experiments/tests/setup-environment.R
# Builds the working tree once in a temporary library. No dependency downloads.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
paper <- dirname(dirname(dirname(normalizePath(gsub("~+~"," ",script,fixed=TRUE)))))
repo <- dirname(paper)
source(file.path(paper,"setup_environment.R"))
source(file.path(paper,"R","package-library.R"))
sandbox <- tempfile("paper setup ")
stopifnot(dir.create(sandbox))
lib <- file.path(sandbox, "test library")
pkg <- file.path(repo,"bdynets")
installed <- setup_gls_environment(repo,lib=lib,install_deps=FALSE)
id <- gls_build_id(pkg)
stopifnot(gls_build_matches(lib,id))
stamp <- file.path(installed,"Meta","gls-build.rds")
files <- c(stamp,file.path(installed,"R","bdynets.rdb"))
before <- file.info(files)$mtime
# Repeated setup in the same R session must reuse the loaded namespace.
setup_gls_environment(repo,lib=lib,install_deps=FALSE)
setup_gls_environment(repo,lib=lib,check=TRUE)
cli <- file.path(paper,"tools","divvy-study.R")
for (name in c("a", "b")) {
  dest <- file.path(sandbox,name)
  args <- c("--vanilla",cli,"--action=setup",paste0("--results-dir=",dest),paste0("--library=",lib))
  stopifnot(system2(file.path(R.home("bin"),"Rscript"),shQuote(args))==0L,
            !dir.exists(file.path(dest,"library")))
}
stopifnot(identical(before,file.info(files)$mtime))
# Same release number, different contents. Probe separate temporary copies.
stopifnot(file.copy(pkg,sandbox,recursive=TRUE))
changed <- file.path(sandbox,"bdynets")
cat("\n# source change\n",file=file.path(changed,"R","gls-api.R"),append=TRUE)
stopifnot(!gls_build_matches(lib,gls_build_id(changed)))
testlib <- file.path(sandbox,"tampered")
stopifnot(dir.create(testlib),file.copy(installed,testlib,recursive=TRUE),
          gls_build_matches(testlib,id))
cat("\n# installed file change\n",file=file.path(testlib,"bdynets","NAMESPACE"),append=TRUE)
stopifnot(!gls_build_matches(testlib,id))
missing <- file.path(sandbox,"missing")
stopifnot(inherits(try(setup_gls_environment(repo,lib=missing,check=TRUE),silent=TRUE),"try-error"),
          !dir.exists(missing))
message("Verified reuse by both setup commands and rejection of stale or missing builds.")
