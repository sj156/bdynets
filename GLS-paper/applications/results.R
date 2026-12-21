# Shared by application launchers, fitting processes and report readers.
# Keep internal job IDs independent of the on-disk spelling.
fit_path <- function(root, model, annual = FALSE) {
  stopifnot(all(model %in% c("gls", "adaptive_gls")))
  dest <- file.path(root,"gls",ifelse(model=="adaptive_gls","adaptive","vanilla"))
  if (annual) file.path(dest,"annual") else dest
}

competitor_path <- function(root, method) {
  group <- switch(method,
    "Graph-WaveNet" = , gwn = "Graph_WaveNet",
    STGCN = , stgcn = "STGCN",
    "sa-PGSS" = , sa_pgss = "sa_pgss",
    "Threshold-NAR" = "threshold_nar",
    PNAR1 = , PNAR2 = , "Ridge-PNAR2" = , pnar = "pnar",
    stop("Unknown competitor: ", method))
  file.path(root, "competitors", group)
}

job_path <- function(root, id) {
  if (id %in% c("gls", "adaptive_gls")) fit_path(root, id) else competitor_path(root, id)
}

# Only aggregate test scores belong here. Retain validation and per-seed
# results in the individual model folders.
publish_scores <- function(root, scores) {
  scores <- scores[c("model", "cells", "RMSE", "MAE", "NLPD", "coverage95")]
  labels <- c(PNAR1="PNAR(1)", PNAR2="PNAR(2)", "Graph-WaveNet"="Graph WaveNet")
  scores$model <- as.character(scores$model)
  rename <- scores$model %in% names(labels)
  scores$model[rename] <- labels[scores$model[rename]]
  stopifnot(nrow(scores)>0L, !anyDuplicated(scores$model), all(scores$cells>0))
  folder <- file.path(root, "competitors")
  dir.create(folder, recursive=TRUE, showWarnings=FALSE)
  pending <- tempfile(tmpdir=folder)
  on.exit(unlink(pending))
  write.csv(scores, pending, row.names=FALSE)
  stopifnot(file.rename(pending, file.path(folder,"scores.csv")))
}

# Published Divvy archives use flat folders. Read them in place.
divvy_fit_path <- function(root, model, annual=FALSE) {
  old <- file.path(root,paste0(if (annual) "annual-" else "",sub("_","-",model)))
  if (file.exists(file.path(old,"checkpoint")) ||
      file.exists(file.path(old,"august-forecasts.csv"))) return(old)
  fit_path(root,model,annual)
}

divvy_competitor_path <- function(root, method) {
  old <- file.path(root,"competitors")
  if (file.exists(file.path(old,"PNAR1.csv"))) return(old)
  competitor_path(root,method)
}
