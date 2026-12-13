# A marker on an existing split-root archive opts in to adaptive additions.
# The separate published pilot and full simulation have independently frozen manifests.
surge_comparison_archive <- function(args) {
  flag <- function(key, default=NULL) panel_family_flag(args,key,default)
  profile <- flag("profile","full")
  output <- flag("output")
  parent <- flag("results-dir", if (is.null(output) && is.null(flag("data-root"))) "~/bdynets-results")
  if (!is.null(parent)) {
    if (!is.null(output) || !is.null(flag("data-root"))) stop("Choose --results-dir or split roots.")
    parent <- path.expand(parent)
    output <- file.path(parent, if (profile=="pilot") "study3-published-pilot" else "study3")
  }
  if (is.null(output)) return(NULL)
  output <- path.expand(output); marker <- file.path(output,"study3-comparison.dcf")
  if (!file.exists(marker)) return(NULL)
  if (!is.null(parent) && file.exists(file.path(parent,"study3-upstream-surges","config.rds")))
    stop("Both a flat Study 3 archive and a marked split archive exist. Choose --output and --data-root explicitly.")
  config <- read.dcf(marker)
  if (nrow(config)!=1L || !identical(colnames(config),c("Cohort","Default")) ||
      !identical(unname(config[1,"Cohort"]),profile) || !identical(unname(config[1,"Default"]),"adaptive") ||
      !profile %in% c("pilot","full")) stop("Study 3 archive marker conflicts with the requested profile or mode: ",marker)
  data <- file.path(output,"panels")
  if (!is.null(flag("data-root")) && normalizePath(path.expand(flag("data-root")),mustWork=TRUE)!=normalizePath(data,mustWork=TRUE))
    stop("Requested --data-root differs from the frozen panels named by the Study 3 comparison archive.")
  if (flag("seed","200425")!="200425") stop("This comparison archive requires the original base seed 200425.")
  root <- file.path(data,"03-surges"); manifest <- file.path(root,"panels.csv")
  sha <- function(path) digest::digest(file=path,algo="sha256")
  expected <- if (profile=="pilot") c("d4bbc8490921d7abbd987166086b96d1ce38360d784d1e6c8e50a3eeec5bddbe","18ba165fac3767459dabf76e8c27db9e8b8c417f82c820f30784db9b9b24cbd5") else
    c("5dff83ee46542f626166cb4d6722e913e97963574fe482849fc199ebb97cf915","c20c8d50773a4670ad949667239d296db5b3e0cc3928825b8c932b022c363bc9")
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
  if (!is.null(flag("replicate")) && profile=="pilot" && !flag("replicate") %in% c("1","1:1"))
    stop("The published pilot contains only replicate 1 for each of the four conditions.")
  list(root=output,profile=profile,args=c(args[!grepl("^--(output|results-dir|data-root)=",args)],
                                         paste0("--output=",output),paste0("--data-root=",data)))
}

surge_published_scores <- function(entry) {
  ref <- file.path(dirname(dirname(entry)),"experiments","03-surges","reference","pilot-001","comparison.csv")
  if (!identical(digest::digest(file=ref,algo="sha256"),"b9b65c3c118ab381721c294b3df0f919ae1d78c0fc2148177c33097e4b297f1b"))
    stop("The published Study 3 pilot score table differs from the verified reference.")
  old <- read.csv(ref)
  old[old$method %in% c("gls","gls-dss","gls-own","gls-own-dss") &
      old$metric %in% c("mae","deviance","intensity_rmse","log_score","coverage95","width95"),]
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
  if (archive$profile!="pilot") return(invisible(NULL))
  # The matching scientific realizations have different serialized RDS checksums.
  # Only the specifically verified replay manifest above identifies this cohort.
  report <- file.path(adaptive,"reports"); current <- read.csv(file.path(report,"comparison.csv"))
  old <- surge_published_scores(entry)
  keys <- c("case","scenario","replicate","method","window","metric","cells")
  current <- current[current$model=="adaptive" & current$method %in% old$method & current$metric %in% old$metric,c(keys,"value","panel_md5")]
  if(anyDuplicated(old[keys]) || anyDuplicated(current[keys])) stop("Duplicate pilot score.")
  matched <- merge(old[c(keys,"value")],current,by=keys,suffixes=c("_published","_adaptive"))
  if(nrow(matched)!=nrow(current)) stop("A published pilot score is missing for a completed adaptive result.")
  matched$published_chains <- rep(3L,nrow(matched)); matched$adaptive_chains <- rep(4L,nrow(matched))
  path <- file.path(report,"published-pilot-comparison.csv")
  bdynets::bdynets_atomic_write(path,function(tmp) write.csv(matched,tmp,row.names=FALSE))
  message("Published three-chain and current four-chain pilot comparisons: ",path)
}
