args <- commandArgs(TRUE)
at <- match("--output",args)
if (is.na(at) || is.na(args[at+1]) || startsWith(args[at+1],"--") ||
    any(!args[-c(at,at+1)] %in% "--smoke"))
  stop("Usage: Rscript run.R --output DIRECTORY [--smoke]")
root <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))))
out <- args[at+1]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
out <- normalizePath(out)
mode <- if ("--smoke" %in% args) "smoke" else "full"
matched <- TRUE
seeds <- if (mode=="smoke") 20260911L else 20260911:20260915
files <- c(list.files(root,pattern="\\.(R|zip|gz)$",full.names=TRUE),
           file.path(root,"../../../../bdynets/R/rolling-neural-models.R"),
           file.path(root,"../../../experiments/directed-grid/benchmarks/sa_pgss_filter.R"))
stopifnot(all(file.exists(files)))
spec <- list(mode=mode,matched=matched,seeds=seeds,hash=setNames(unname(tools::md5sum(files)),basename(files)))
manifest <- file.path(out,paste0(group,"-configuration.rds"))
if (file.exists(file.path(out,"configuration.json")) ||
    (file.exists(manifest) && !identical(readRDS(manifest),spec))) stop("Choose a fresh output directory.")
saveRDS(spec,manifest)
lib <- file.path(out,paste0(group,"-R-library"))
dir.create(lib,showWarnings=FALSE)
Sys.setenv(R_LIBS=paste(c(lib,.libPaths()),collapse=.Platform$path.sep),
           OPENBLAS_NUM_THREADS=1,OMP_NUM_THREADS=1,MKL_NUM_THREADS=1)
run <- function(script,args,log="") {
  status <- system2(file.path(R.home("bin"),"Rscript"),shQuote(c(file.path(root,script),args)),
                    stdout=log,stderr=if (nzchar(log)) log else "")
  if (status!=0) stop(script," failed. ",log)
}
stage <- function(dir,name,script,args) {
  dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  old <- setwd(dir)
  on.exit(setwd(old))
  marker <- paste0(name,".done")
  if (file.exists(marker)) return()
  message("Running ",dir,"/",name)
  run(script,args,file.path(dir,paste0(name,".log")))
  stopifnot(file.create(marker))
}
run("setup.R",c(root,lib))
folder <- file.path(out,"reference")
if (group=="glss") {
  for (b in 1:3)
    stage(if (b==1) folder else file.path(folder,paste0("block-",b)),
          "glss","glss.R",c(root,"reference",mode,b))
} else {
  stage(file.path(out,"counts"),"count-benchmarks","counts.R",root)
  for (model in c("Graph-WaveNet","STGCN"))
    for (seed in seeds) stage(folder,paste(model,seed,sep="-"),"neural.R",c(root,model,seed,"reference",mode))
}
run("score.R",c(root,out,group))
