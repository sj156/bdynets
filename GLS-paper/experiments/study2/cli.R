# The public GLS and competitors scripts have their own fixed entry points.
s2_options <- function(group, entry, args) {
  if (any(!grepl("^--[a-z-]+=.+$", args))) stop("Use --option=value.")
  keys <- sub("^--([^=]+)=.*$", "\\1", args)
  if (anyDuplicated(keys)) stop("Repeated option.")
  opt <- setNames(sub("^--[^=]+=", "", args), keys)
  allowed <- c("action", "cores", "workers", "profile", "study", "replicate", "data-root",
               "output", "gls-root", "competitors-root", "unstable", "method", "task", "dss-loss", "model")
  if (any(!keys %in% allowed)) stop("Unknown option: ", paste(setdiff(keys, allowed), collapse = ", "))
  get <- function(key, fallback) if (key %in% names(opt)) opt[[key]] else fallback
  integer_option <- function(key, fallback) {
    x <- get(key, as.character(fallback))
    if (!grepl("^[1-9][0-9]*$", x) || !is.finite(as.numeric(x)) || as.numeric(x) > .Machine$integer.max)
      stop("--", key, " must be a positive integer.")
    as.integer(x)
  }
  profile <- match.arg(get("profile", "full"), c("full", "smoke"))
  replicas <- strsplit(get("replicate", if (profile == "smoke") "1" else "1:10"), ",", fixed = TRUE)[[1L]]
  reps <- unique(unlist(lapply(replicas, function(x) {
    if (!grepl("^[0-9]+(:[0-9]+)?$", x)) stop("Use --replicate=1:10 or --replicate=1,3.")
    z <- as.integer(strsplit(x, ":", fixed = TRUE)[[1L]])
    if (anyNA(z) || any(z < 1L | z > 50L)) stop("Replicate IDs must be in 1:50.")
    if (length(z) == 2L) seq.int(z[1L], z[2L]) else z
  })))
  root <- path.expand("~/bdynets-results")
  criterion <- match.arg(get("dss-loss", "mean_neg_log_prob"), c("mean_neg_log_prob", "poisson_deviance"))
  adaptive <- match.arg(get("model", "vanilla"), c("vanilla", "adaptive")) == "adaptive"
  if (adaptive && group == "competitors") stop("--model=adaptive is a GLS specification.")
  out <- path.expand(get("output", file.path(root, paste0("study2-", group))))
  studies <- match.arg(get("study", "both"), c("both", "signal", "paired"))
  config <- list(adaptive = adaptive, dss_loss = criterion, group = group, entry = entry, here = file.path(dirname(dirname(entry)), "experiments", "study2"),
    action = match.arg(get("action", "plan"), c("plan", "run", "data", "report")),
    profile = profile, studies = if (studies == "both") c("signal", "paired") else studies,
    reps = reps, cores = integer_option("cores", 12L), workers = integer_option("workers", 1000L),
    output = out, data_root = path.expand(get("data-root", file.path(root, "study2-data"))),
    gls_root = path.expand(get("gls-root", if (group == "gls") out else file.path(root, "study2-gls"))),
    competitors_root = path.expand(get("competitors-root", if (group == "competitors") out else file.path(root, "study2-competitors"))),
    unstable = match.arg(get("unstable", "redraw"), c("redraw", "record")),
    methods = get("method", "all"))
  if (group == "gls") config$output <- file.path(config$output, criterion)
  config$gls_root <- file.path(config$gls_root, criterion)
  if (group == "report") config$output <- file.path(config$output, criterion)
  config$study_root <- Sys.getenv("BDYNETS_FLAT_STUDY_ROOT")
  if (nzchar(config$study_root)) {
    suffix <- if (criterion == "mean_neg_log_prob") "" else paste0("-",gsub("_","-",criterion))
    state <- file.path(config$study_root,"workers")
    config$data_root <- file.path(state,"generation")
    config$gls_root <- file.path(state,paste0("gls",suffix))
    config$competitors_root <- file.path(state,"competitors")
    reports <- file.path(config$study_root,"reports")
    if (nzchar(suffix)) reports <- file.path(reports,gsub("_","-",criterion))
    config$output <- if (group == "report" || config$action == "report") reports else
      config[[paste0(group,"_root")]]
  }
  if (adaptive) {
    config$vanilla_root <- config$gls_root
    if (group == "gls" && !nzchar(config$study_root)) config$gls_root <- file.path(out,criterion)
    config$gls_root <- file.path(config$gls_root, "adaptive-hierarchical")
    config$output <- if (group == "report" || config$action == "report")
      file.path(config$output, "adaptive-report") else config$gls_root
  }
  for (path in config[c("output", "data_root", "gls_root", "competitors_root")])
    if (!grepl("^(/|[A-Za-z]:[/\\\\])", path)) stop("Use absolute output and data paths.")
  if (group != "competitors" && config$methods != "all") stop("--method is for the competitors script.")
  if (config$methods != "all" && any(!strsplit(config$methods, ",", fixed = TRUE)[[1L]] %in%
      s2_methods("competitors", "signal"))) stop("Unknown competitor.")
  config
}
s2_cases <- function(study, profile = "full") {
  if (study == "signal") return(sprintf("signal_%.2f", if (profile == "smoke") .10 else c(0, .10, .15)))
  base <- c("physical_static", "physical_dynamic", "mixed_static", "mixed_dynamic")
  c(base, paste0(base, "_q015"))
}
s2_methods <- function(group, study, adaptive = FALSE) {
  if (group == "gls" && isTRUE(adaptive)) return(if (study == "signal") "adaptive_gls" else
    c("adaptive_static_physical", "adaptive_dynamic_physical", "adaptive_dynamic_constant"))
  if (group == "gls") return(if (study == "signal") "gls" else
    c("static_physical", "dynamic_physical", "dynamic_constant"))
  c("pnar1", "pnar2", "sa-pgss", "stgcn", "graph-wavenet", "lasso", "pooled-pnar")
}
s2_selected <- function(config, study) {
  methods <- s2_methods(config$group, study, config$adaptive)
  if (config$methods == "all") methods else intersect(methods, strsplit(config$methods, ",", fixed = TRUE)[[1L]])
}
s2_folder <- function(root, rep, study) {
  if (nzchar(Sys.getenv("BDYNETS_FLAT_STUDY_ROOT"))) return(file.path(root,sprintf("%s-rep-%03d",study,rep)))
  file.path(root,"rolling-half",sprintf("rep-%03d",rep),study)
}
s2_flat <- function(config) length(config$study_root) == 1L && nzchar(config$study_root)
s2_case_dir <- function(config,rep,id) {
  condition <- if (startsWith(id,"signal_")) sprintf("signal-%03d",round(100*as.numeric(sub("signal_","",id)))) else
    paste("paired",if(endsWith(id,"_q015")) "015" else "010",gsub("_","-",sub("_q015$","",id)),sep="-")
  file.path(config$study_root,condition,sprintf("rep-%03d",rep))
}
s2_method_dir <- function(config,rep,folder,id,method,group=config$group) {
  if (s2_flat(config)) {
    if (group == "gls" && config$dss_loss != "mean_neg_log_prob") method <- paste(method,config$dss_loss,sep="-")
    return(file.path(s2_case_dir(config,rep,id),gsub("_","-",method)))
  }
  if (group == "gls" && startsWith(id,"signal_")) return(file.path(folder,method))
  file.path(folder,if(group=="gls") "fits" else "benchmarks",id,method)
}
s2_input <- function(config,rep,folder,id) {
  if (s2_flat(config)) file.path(s2_case_dir(config,rep,id),"data.rds") else
    file.path(folder,"inputs",paste0(id,".rds"))
}
