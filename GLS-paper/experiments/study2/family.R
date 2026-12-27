# Collect the configured decisions from the scored models, including archived
# workers whose compact score table retained only the validation-selected row.
s2_family_scores <- function(config,rep,study,meta,
                             ids = s2_cases(study,config$profile),
                             methods = s2_methods("gls",study,config$adaptive)) {
  adaptive <- isTRUE(config$adaptive)
  prefix <- if (adaptive) "adaptive_" else ""
  folder <- s2_folder(config$gls_root,rep,study)
  rows <- list()
  for (method in methods) for (id in ids) {
    dest <- s2_method_dir(config,rep,folder,id,method,"gls")
    record <- file.path(dest,"job.rds")
    if (!file.exists(record)) stop("Missing GLS fit record: ",record)
    job <- readRDS(record); key <- job$identity
    if (!identical(job$status,"complete") || !identical(key$profile,config$profile) ||
        !identical(key$data,meta$hashes) || !identical(key$seed,meta$seed) ||
        (adaptive && !identical(key$specification,"adaptive-hierarchical-calendar-v3")) ||
        (!adaptive && !is.null(key$model)) || (!is.null(key$case) && !identical(key$case,id)) ||
        (!is.null(key$method) && !identical(key$method,method)))
      stop("Incompatible or incomplete GLS fit: ",record)
    rule <- bdynets:::.gls_launcher_selection()
    if (!identical(key$selection, rule) && !(is.null(key$selection) && rule == "dss"))
      stop("Incompatible selection rule in ", record)
    decisions <- c("continuous", if (rule == "dss") "paired_1se")
    signal <- study == "signal"
    fit_dir <- if (signal && !s2_flat(config)) id else ""
    files <- if (signal) c(file.path(fit_dir,"fit.rds"),file.path(fit_dir,"arm_settings.rds"),
                            "tables/gls_performance.csv") else c("fit.rds","settings.rds","scores.csv")
    files <- sub("^/","",files)
    if (!all(files %in% names(job$hashes)) || !identical(job$hashes[files],
        s2_hash(setNames(file.path(dest,files),files)))) stop("Changed fit or forecast artifact: ",dest)
    if (signal) {
      table <- read.csv(file.path(dest,files[3]))
      table <- table[sprintf("signal_%.2f",table$signal) == id,,drop=FALSE]
      stopifnot(setequal(table$Model,c("GLS",if (rule == "dss") "GLSS")),nrow(table)==length(decisions))
      summary <- ifelse(table$Model=="GLS","continuous","paired_1se")
      values <- setNames(table[unname(s2_metric_names)],s2_primary_metrics)
    } else {
      table <- read.csv(file.path(dest,"scores.csv"))
      table <- table[table$summary %in% c("continuous","paired_1se"),,drop=FALSE]
      stopifnot(setequal(table$summary,decisions),nrow(table)==length(decisions),
                all(table$method==method),all(table$case_id==id))
      summary <- table$summary; values <- table[s2_primary_metrics]
    }
    rows[[length(rows)+1L]] <- data.frame(study=study,replicate=rep,seed=meta$seed,
      case=id,model=if(adaptive) "adaptive" else "vanilla",specification=sub("^adaptive_","",method),
      decision=summary,method=paste0(prefix,ifelse(summary=="continuous","gls","glss")),values,
      row.names=NULL)
  }
  s2_bind(rows)
}

s2_family_report <- function(vanilla,adaptive) {
  rows <- list()
  vanilla$family <- TRUE
  for (r in vanilla$reps) for (study in vanilla$studies) {
    path <- file.path(s2_folder(vanilla$data_root,r,study),
                      if(s2_flat(vanilla)) "generation.rds" else "data.rds")
    if (!file.exists(path) || !identical(readRDS(path)$status,"complete")) stop("Missing frozen inputs: ",path)
    meta <- s2_data(vanilla,r,study)
    for (config in list(vanilla,adaptive)) rows[[length(rows)+1L]] <- s2_family_scores(config,r,study,meta)
  }
  s2_write_family(s2_bind(rows),file.path(vanilla$output,"gls-family"))
}

s2_write_family <- function(rows,out) {
  keys <- c("study","case","specification","decision")
  id <- c(keys,"replicate","seed")
  z <- merge(rows[rows$model=="adaptive",c(id,s2_primary_metrics)],
             rows[rows$model=="vanilla",c(id,s2_primary_metrics)],by=id,suffixes=c(".adaptive",".vanilla"))
  stopifnot(nrow(z)==sum(rows$model=="adaptive"),!anyDuplicated(z[id]))
  deltas <- z[id]
  for (metric in s2_primary_metrics)
    deltas[[metric]] <- z[[paste0(metric,".adaptive")]] - z[[paste0(metric,".vanilla")]]
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  save <- function(x,name) bdynets::bdynets_atomic_write(file.path(out,name),function(tmp) write.csv(x,tmp,row.names=FALSE))
  save(rows,"forecast_by_replicate.csv")
  save(s2_summary(rows,c(keys,"model","method"),s2_primary_metrics),"forecast_summary.csv")
  save(deltas,"adaptive_minus_vanilla_by_replicate.csv")
  save(s2_summary(deltas,keys,s2_primary_metrics),"adaptive_minus_vanilla_summary.csv")
  message("GLS family forecasts and matched differences: ",out)
}
