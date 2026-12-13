# The standalone fitter and public drivers share the same sampling schedule.
s4_chain_schedule <- function(profile) {
  profile <- match.arg(profile,c("full","smoke"))
  if(profile=="full") list(n_chains=4L,n_iter=15000L,burn_mcmc=5000L,thin=1L)
  else list(n_chains=3L,n_iter=20L,burn_mcmc=10L,thin=1L)
}
# Public scripts supply their fixed group.
s4_options <- function(group, entry, args) {
  if (any(!grepl("^--[a-z-]+=.+$", args))) stop("Use --option=value.")
  keys <- sub("^--([^=]+)=.*$", "\\1", args)
  allowed <- c("action","cores","workers","output","data-root","profile","replicate","scenario","method","cxx","task","model")
  if (anyDuplicated(keys) || any(!keys %in% allowed)) stop("Unknown or repeated option.")
  opt <- setNames(sub("^--[^=]+=", "", args), keys)
  get <- function(key, fallback) if (key %in% names(opt)) opt[[key]] else fallback
  int <- function(x, limit = 100000L) {
    n <- suppressWarnings(as.numeric(x))
    if (length(n) != 1L || !is.finite(n) || n < 1 || n != floor(n) || n > limit) stop("Invalid positive integer: ",x)
    as.integer(n)
  }
  profile <- match.arg(get("profile","full"),c("full","smoke"))
  parts <- strsplit(get("replicate",if(profile=="smoke") "1" else "1:50"),",",fixed=TRUE)[[1L]]
  reps <- unlist(lapply(parts,function(x) {
    if (!grepl("^[0-9]+(:[0-9]+)?$",x)) stop("Use --replicate=1:50 or --replicate=1,3.")
    z <- vapply(strsplit(x,":",fixed=TRUE)[[1L]],int,integer(1),limit=100L)
    if(length(z)==1L) z else {
      if(z[2L]<z[1L]) stop("Replicate ranges must increase.")
      seq.int(z[1L],z[2L])
    }
  }),use.names=FALSE)
  if(anyDuplicated(reps)) stop("Duplicate replicate IDs.")
  pick <- function(value, choices) {
    if(value=="all") return(choices)
    x <- strsplit(value,",",fixed=TRUE)[[1L]]
    if(anyDuplicated(x)||any(!x %in% choices)) stop("Choose from ",paste(choices,collapse=", "))
    x
  }
  cases <- c("rho-015","rho-020","rho-025","rho-030")
  model <- match.arg(get("model","vanilla"),c("vanilla","adaptive"))
  if(model=="adaptive" && group=="competitors") stop("--model=adaptive is a GLS specification.")
  gls_method <- if(model=="adaptive") "adaptive-gls" else "gls"
  methods <- if(group=="gls") gls_method else c("poisson-lasso","pnar-1","pnar-2","pdp","sa-pgss","graph-wavenet")
  root <- path.expand("~/bdynets-results")
  config <- list(model=model,group=group,entry=entry,here=file.path(dirname(dirname(entry)),"experiments","04-sign-reversal"),
    action=match.arg(get("action","plan"),c("plan","data","run","report")),profile=profile,reps=reps,
    cases=pick(get("scenario","all"),cases),methods=pick(get("method","all"),methods),
    cores=int(get("cores","4")),workers=int(get("workers","100000")),
    output=path.expand(get("output",file.path(root,"study4"))),
    data_root=path.expand(get("data-root",if(s4_flat()) get("output",NULL) else file.path(root,"study4-data"))),
    cxx=get("cxx",Sys.getenv("CXX17","g++")))
  for(path in config[c("output","data_root")])
    if(!grepl("^(/|[A-Za-z]:[/\\\\])",path)) stop("Use absolute output and data paths.")
  config
}
s4_tasks <- function(config) expand.grid(replicate=config$reps,case=config$cases,stringsAsFactors=FALSE)
s4_flat <- function() nzchar(Sys.getenv("BDYNETS_FLAT_STUDY_ROOT"))
s4_rep <- function(root,rep) {
  if (s4_flat()) root <- file.path(root,"replicates")
  file.path(root,sprintf("rep-%03d",rep))
}
s4_case <- function(rep_dir,id) {
  if (s4_flat()) file.path(dirname(dirname(rep_dir)),id,basename(rep_dir)) else file.path(rep_dir,id)
}
s4_rep_parent <- function(case) {
  if (s4_flat()) file.path(dirname(dirname(case)),"replicates",basename(case)) else dirname(case)
}
s4_case_id <- function(case) if (s4_flat()) basename(dirname(case)) else basename(case)
s4_data_name <- function() if (s4_flat()) "data.rds" else "panel.rds"
s4_methods <- function(case) if (s4_flat()) case else file.path(case,"methods")
s4_gls_dir <- function(case,methods,type="dynamic") {
  if (identical(type,"adaptive")) {
    if (s4_flat()) return(file.path(case,"adaptive-gls"))
    return(file.path(case,methods,"adaptive-gls"))
  }
  if (s4_flat()) file.path(case,"gls") else file.path(case,methods,"gls-dynamic")
}
s4_records <- function(case) if (s4_flat()) case else file.path(case,"run-records")
s4_inputs <- function(case) file.path(case,c(s4_data_name(),"truth.rds"))

s4_method_dir <- function(config) if(config$profile=="smoke") "smoke-methods" else "methods"
