# Both Study 2 R entry points delegate to the manuscript Section 5 driver.
study2_cli <- function(arm, entry, args=commandArgs(TRUE)) {
  script <- normalizePath(entry, winslash="/", mustWork=TRUE)
  driver <- file.path(dirname(script),"..","experiments","directed-grid","run_replicates.py")
  if (any(!grepl("^--[a-z-]+=.+$",args)))
    stop("Options use --name=value. See GLS-paper/study2-README.md.")
  keys <- sub("^--([^=]+)=.*","\\1",args)
  accepted <- c("action","profile","study","replicate","first","last","workers","cores",
                "device","unstable","output")
  if(anyDuplicated(keys) || any(!keys %in% accepted))
    stop("Study 2 now runs manuscript Sections 5.1 and 5.2. Use --study=both|signal|paired, ",
      "--replicate=1:50, --workers and --cores. See GLS-paper/study2-README.md.")
  opt <- setNames(sub("^[^=]+=","",args),keys)
  get <- function(key,default) if(key %in% names(opt)) opt[[key]] else default
  if(get("profile","full")!="full")
    stop("The unified manuscript workflow uses the full profile. Use --replicate=1 for one formal panel.")
  actions <- c(plan="plan",data="data",run="run",report="summary")
  action <- get("action","plan")
  if(!action %in% names(actions)) stop("Choose --action=plan|data|run|report.")
  python <- Sys.getenv("BDYNETS_PYTHON",unset=if(.Platform$OS.type=="windows") "python" else "python3")
  if(!nzchar(Sys.which(python))) stop("Set BDYNETS_PYTHON to a Python 3.9+ executable.")
  flags <- c(actions[[action]],paste0("--arm=",arm))
  for(key in intersect(names(opt),c("study","first","last","workers","cores","device","unstable","output")))
    flags <- c(flags,paste0("--",key,"=",opt[[key]]))
  if("replicate" %in% names(opt)) {
    if(any(c("first","last") %in% names(opt)) ||
       !grepl("^[0-9]+(:[0-9]+)?$",opt[["replicate"]]))
      stop("Use one replicate ID or one increasing range, such as --replicate=1:50.")
    bounds <- strsplit(opt[["replicate"]],":",fixed=TRUE)[[1]]
    flags <- c(flags,paste0("--first=",bounds[1]),paste0("--last=",tail(bounds,1)))
  }
  rscript <- file.path(R.home("bin"),if(.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  flags <- c(driver,flags,paste0("--rscript=",rscript))
  status <- system2(python,vapply(flags,shQuote,character(1)))
  if(status != 0L) stop("Study 2 ",arm," command failed (exit ",status,").",call.=FALSE)
  invisible(NULL)
}
