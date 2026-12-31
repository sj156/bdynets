.neural_python <- function() {
  python <- Sys.getenv("BDYNETS_PYTHON", "python3")
  if (!nzchar(python)) python <- "python3"
  python <- Sys.which(path.expand(python))
  if (!nzchar(python)) stop("Set BDYNETS_PYTHON to the Python executable with torch and numpy.")
  unname(python)
}

# The only Python inputs that contain outcomes are restricted to training rows.
run_neural <- function(d, method, profile, seed, cores, folder, root) {
  stopifnot(method %in% c("gwn", "stgcn", "mlp"), profile %in% c("smoke", "pilot", "full"),
            d$app %in% c("divvy", "pems", "chicago"), length(seed)==1L, is.finite(seed),
            seed>=0, seed<=.Machine$integer.max, seed==as.integer(seed), cores>=1L)
  nv <- switch(d$app, divvy=length(d$validation), pems=192L, chicago=8L)
  if (d$app == "divvy") stopifnot(nv > 0L, identical(tail(d$tr, nv), d$validation))
  nt <- length(d$tr)
  ii <- d$te
  k <- ncol(d$Y)
  lags <- as.integer(names(d$lag_counts))
  desired <- switch(d$app, divvy=c(1L,2L,3L,4L,8L,56L), pems=c(1L,480L), chicago=1:2)
  stopifnot(nt>nv+1L, length(ii)>0L, nt<min(ii),
            all(d$tr==seq_len(nt)), identical(as.integer(ii),seq.int(min(ii),nrow(d$Y))),
            is.logical(d$quality), identical(dim(d$quality),dim(d$Y)),
            !anyNA(d$quality), identical(dim(d$mask),c(length(ii),k)),
            all(d$quality[ii,,drop=FALSE]==d$mask), identical(sort(lags),desired),
            identical(dim(d$graph$A),c(k,k)), nrow(d$Q)==nrow(d$Y),
            is.null(d$history) || identical(dim(d$history),dim(d$Y)))
  python <- .neural_python()
  script <- normalizePath(file.path(root,"neural","train.py"),mustWork=TRUE)
  work <- file.path(folder,"neural")
  dir.create(work,recursive=TRUE,showWarnings=FALSE)
  work <- normalizePath(work,mustWork=TRUE)
  write_mat <- function(x,name) {
    stopifnot(all(is.finite(x)))
    write.table(x,file.path(work,paste0(name,".csv")),row.names=FALSE,col.names=FALSE,sep=",")
  }
  # Omit gap rows because every permitted input has already been aligned to its target.
  rows <- c(d$tr,ii)
  write_mat(d$Y[d$tr,,drop=FALSE],"train")
  write_mat(1L*d$quality[d$tr,,drop=FALSE],"quality")
  write_mat(d$graph$A,"A")
  write_mat(d$Q[rows,,drop=FALSE],"Q")
  if (!is.null(d$history)) write_mat(d$history[rows,,drop=FALSE],"history")
  for (h in names(d$lag_counts)) {
    z <- d$lag_counts[[h]]
    stopifnot(identical(dim(z),dim(d$Y)))
    write_mat(z[rows,,drop=FALSE],paste0("lag",h))
  }
  threads <- as.integer(Sys.getenv("BDYNETS_NEURAL_THREADS","1"))
  stopifnot(is.finite(threads),threads>0L)
  threads <- min(threads,as.integer(cores))
  env <- paste0(c("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS",
                  "VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"),"=",threads)
  args <- c("-B",shQuote(script),shQuote(work),method,profile,d$app,as.integer(seed),threads,nv,
            length(ii),as.integer(!is.null(d$history)),paste(desired,collapse=","))
  log <- file.path(work,"train.log")
  status <- system2(python,args,stdout=log,stderr=log,env=env)
  if (status!=0L) stop("Neural job failed, see ",log,"\n",paste(tail(readLines(log,warn=FALSE),12),collapse="\n"))
  mu <- as.matrix(read.csv(file.path(work,"pred.csv"),header=FALSE))
  meta <- read.csv(file.path(work,"metadata.csv"),stringsAsFactors=FALSE)
  stopifnot(identical(dim(mu),c(length(ii),k)),all(is.finite(mu)),all(mu>=0),
            nrow(meta)==1L,meta$ntrain==nt,meta$nvalidation==nv,meta$epoch>=1L,meta$epoch<=meta$epoch_cap)
  dimnames(mu) <- dimnames(d$Y[ii,,drop=FALSE])
  list(mu=mu,metadata=as.list(meta))
}
