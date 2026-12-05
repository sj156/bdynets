args <- commandArgs(TRUE)
deps <- c("BayesLogit","digest","filelock","curl","data.table","ggplot2","jsonlite","magrittr","Rcpp","posterior","torch")
missing <- deps[!vapply(deps,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) install.packages(missing,lib=args[2],repos="https://cloud.r-project.org")
stopifnot(all(vapply(deps,requireNamespace,logical(1),quietly=TRUE)))
pkg <- file.path(args[1],"bdynets-source.tar.gz")
stamp <- file.path(args[2],"bdynets-source.md5")
hash <- unname(tools::md5sum(pkg))
if(!file.exists(stamp) || !identical(readLines(stamp),hash) || !dir.exists(file.path(args[2],"bdynets"))){
  install.packages(pkg,repos=NULL,type="source",lib=args[2])
  stopifnot(file.exists(file.path(args[2],"bdynets","DESCRIPTION")))
  writeLines(hash,stamp)
}
if (!torch::torch_is_installed()) torch::install_torch()
