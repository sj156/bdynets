# A marker on an existing split-root archive opts in to adaptive additions.
surge_comparison_archive <- function(args) {
  flag <- function(key, default=NULL) panel_family_flag(args,key,default)
  profile <- flag("profile","full")
  output <- flag("output")
  parent <- flag("results-dir", if (is.null(output) && is.null(flag("data-root"))) "~/bdynets-results")
  if (!is.null(parent)) {
    if (!is.null(output) || !is.null(flag("data-root"))) stop("Choose --results-dir or split roots.")
    parent <- path.expand(parent)
    output <- file.path(parent,"study3")
  }
  if (is.null(output)) return(NULL)
  output <- path.expand(output); marker <- file.path(output,"study3-comparison.dcf")
  if (!file.exists(marker)) return(NULL)
  if (!is.null(parent) && file.exists(file.path(parent,"study3-upstream-surges","config.rds")))
    stop("Both a flat Study 3 archive and a marked split archive exist. Choose --output and --data-root explicitly.")
  config <- read.dcf(marker)
  if (nrow(config)!=1L || !identical(colnames(config),c("Cohort","Default")) ||
      !identical(unname(config[1,"Cohort"]),profile) || !identical(unname(config[1,"Default"]),"adaptive") ||
      profile!="full") stop("Study 3 archive marker conflicts with the requested profile or mode: ",marker)
  data <- file.path(output,"panels")
  if (!is.null(flag("data-root")) && normalizePath(path.expand(flag("data-root")),mustWork=TRUE)!=normalizePath(data,mustWork=TRUE))
    stop("Requested --data-root differs from the frozen panels named by the Study 3 comparison archive.")
  if (flag("seed","200425")!="200425") stop("This comparison archive requires the original base seed 200425.")
  root <- file.path(data,"03-surges"); manifest <- file.path(root,"panels.csv")
  sha <- function(path) digest::digest(file=path,algo="sha256")
  expected <- c("5dff83ee46542f626166cb4d6722e913e97963574fe482849fc199ebb97cf915","c20c8d50773a4670ad949667239d296db5b3e0cc3928825b8c932b022c363bc9")
  if (!identical(c(sha(manifest),sha(file.path(root,"config.rds"))),expected))
    stop("Frozen Study 3 manifest/configuration differs from the verified ",profile," archive.")
  m <- read.csv(manifest); pair_dirs <- dirname(file.path(root,m$path))
  if (!identical(unname(tools::md5sum(file.path(root,m$path))),m$panel_md5)) stop("Study 3 frozen panel checksum mismatch.")
  for (i in seq_len(nrow(m))) {
    info <- readRDS(file.path(pair_dirs[i],"panel-info.rds"))
    fields <- c("case","scenario","replicate","profile","seed","panel_md5")
    if (!identical(info[fields],lapply(m[i,fields],unname))) stop("Study 3 panel metadata mismatch: ",pair_dirs[i])
  }
  supplied <- sub("=.*$","",sub("^--","",args))
  known <- c("profile","action","results-dir","output","data-root","replicate","scenario","method","cores","seed","checkpoint-every","chunk-size","resume")
  if (anyDuplicated(supplied) || any(!supplied %in% known)) stop("Unknown or repeated Study 3 comparison-archive option.")
  if (flag("action","plan")=="data" && !is.null(flag("method"))) stop("The shared data action takes no --method.")
  if (!is.null(flag("scenario")) && flag("scenario")!="all" &&
      !all(strsplit(flag("scenario"),",",fixed=TRUE)[[1]] %in% m$scenario)) stop("Unknown Study 3 scenario.")
  list(root=output,profile=profile,args=c(args[!grepl("^--(output|results-dir|data-root)=",args)],
                                         paste0("--output=",output),paste0("--data-root=",data)))
}

surge_archive_report <- function(archive,entry) {
  if (any(grepl("^--(scenario|replicate|method)=",archive$args)))
    stop("The report covers the entire cohort. Omit scenario, replicate and method options.")
  adaptive <- file.path(archive$root,"adaptive","03-surges")
  if (!file.exists(file.path(adaptive,"config.rds"))) {
    message("No adaptive results are available yet for the ",archive$profile," Study 3 cohort.")
    return(invisible(NULL))
  }
  adaptive_study_entry(3L,entry,archive$args)
  invisible(NULL)
}
