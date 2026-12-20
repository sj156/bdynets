# Shared-panel contract for the Study 1 and 3 arms (small real R fits).
# Unified Study 2 arm concurrency is covered in directed-grid/tests/test_split_arms.py.
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
if (!file.exists(script)) script <- gsub("~+~"," ",script,fixed=TRUE)
src <- dirname(dirname(normalizePath(script)))
source(file.path(src,"designs.R"))
source(file.path(src,"methods.R"))
source(file.path(src,"workflow.R"))
source(file.path(src,"study.R"))

check_study_arms <- function() {
  tmp <- tempfile("bdynets study arms ")
  dir.create(tmp)
  on.exit(unlink(tmp,recursive=TRUE))
  data_option <- character()
  cli <- function(path, ..., profile="smoke", output=tmp, error=NULL) {
    args <- c(file.path(src,path), if (!is.null(output)) paste0("--output=",output),
              if (!is.null(profile)) paste0("--profile=",profile),data_option,...)
    log <- suppressWarnings(system2(file.path(R.home("bin"),"Rscript"),
      vapply(args,shQuote,character(1)),stdout=TRUE,stderr=TRUE))
    if(is.null(error)) {
      if (!is.null(attr(log,"status"))) stop(paste(log,collapse="\n"))
    } else if (is.null(attr(log,"status")) || !any(grepl(error,log,fixed=TRUE))) {
      stop("Expected error: ",error,"\n",paste(log,collapse="\n"))
    }
    invisible(log)
  }
  prev <- setwd(tmp)
  on.exit(setwd(prev),add=TRUE,after=FALSE)

  stopifnot(identical(study_replicates(NULL,"full"),1:50),
            identical(study_replicates(NULL,"smoke"),1L),
            identical(study_replicates("4:6,1","full"),c(4:6,1L)),
            inherits(try(study_replicates("51","full"),silent=TRUE),"try-error"),
            inherits(try(study_replicates("1:2,2","full"),silent=TRUE),"try-error"))
  graph_error <- experiment_catalog[["01-graph-error"]]
  stopifnot(identical(graph_error$arms$gls, "gls"),
            identical(graph_error$scenarios, c("T50-error0","T50-error25")),
            identical(graph_error$arms$competitors, c("pooled-pnar","pnar1","pnar2","poisson-lasso",
                                                     "sa-pgss","stgcn","graph-wavenet")))
  stopifnot(identical(experiment_catalog[[2L]]$arms$competitors, graph_error$arms$competitors),
            identical(head(experiment_catalog[[2L]]$methods, 4L), c("poisson-lasso","gls-static","gls","gls-flat")),
            identical(experiment_catalog[[3L]]$methods, c("gls-own","gls","pnar","sa-pgss","graph-wavenet")))
  cases <- c("T50-error0","mixed-dynamic","local-on-transmit-on")
  competitors <- c("pooled-pnar","poisson-lasso","pnar")
  for (i in c(1L, 3L)) {
    data_parent <- tmp
    data_option <- character()
    case_root <- file.path(tmp,study_cases[i])
    panels_root <- file.path(data_parent,study_cases[i])
    scenario <- paste0("--scenario=",cases[i])
    gls <- file.path("..","tools",paste0("study",i,"-gls.R"))
    competitor <- file.path("..","tools",paste0("study",i,"-competitors.R"))
    for (entry in c(gls,competitor)) {
      plan_root <- file.path(tmp,paste0("plan-",i,"-",basename(entry)))
      cli(entry,profile="pilot",output=plan_root,error="Choose --profile=full")
      stopifnot(!dir.exists(plan_root))
      plan <- cli(entry,profile=NULL,output=plan_root)
      stopifnot(any(grepl("49, 50",plan)),any(grepl("Method jobs: ",plan)),
                file.exists(plan_root) == (i == 1L))
      if (entry == competitor) stopifnot(paste("Method jobs:", c(700L,2100L,600L)[i]) %in% plan)
      subset_plan <- cli(entry,"--action=plan",scenario,"--replicate=1,3",output=file.path(tmp,"subset-plan"))
      stopifnot(any(subset_plan == "Replicate IDs: 1, 3"), any(subset_plan == "Shared panels: 2"))
    }
    if (i == 1L) {
      direct <- file.path(tmp,"direct-run")
      log <- cli(competitor,"--action=run",scenario,"--method=pooled-pnar",output=direct)
      stopifnot(any(log == "Method jobs: 1"),
                file.exists(file.path(direct,study_cases[i],cases[i],"rep-00001","pooled-pnar","job.rds")))
    } else cli(gls,"--action=run",scenario,"--method=gls",error="Generate the shared panels first")
    cli(gls,"--action=data",scenario,"--replicate=1:2")
    paths <- read.csv(file.path(panels_root,"panels.csv"))
    stopifnot(identical(paths$replicate,1:2),length(unique(paths$seed))==2,
              identical(unname(tools::md5sum(file.path(panels_root,paths$path))),paths$panel_md5))
    cli(gls,"--action=run",scenario,paste0("--method=",competitors[i]),error="Choose from")
    cli(competitor,"--action=run",scenario,"--method=gls",error="Choose from")
    gls_methods <- "gls"
    log <- cli(gls, "--action=run", scenario, paste0("--method=", paste(gls_methods, collapse=",")))
    stopifnot(!any(grepl("ETA remaining|coefficient blocks accepted:", log)))
    rep_dir <- file.path(case_root, dirname(paths$path[1]))
    fit <- readRDS(file.path(rep_dir, "gls", "fit.rds"))
    expected_affinity <- if (i == 3L) "graph_laplace" else "fixed"
    stopifnot(identical(fit$control$affinity_model, expected_affinity))
    expected_grid <- if (i == 1L) (90:99) / 100 else c(.90, .95, .98, .995)
    expected_update <- if (i == 1L) "collapsed" else bdynets::gls_control()$discount_update
    stopifnot(identical(fit$control$discount_grid, expected_grid),
              isTRUE(all.equal(fit$control$discount_prior, rep(1/length(expected_grid), length(expected_grid)))),
              identical(fit$control$discount_update, expected_update),
              identical(fit$control$local_prior_refresh, i == 1L))
    stopifnot(identical(vapply(fit$chains, "[[", integer(1), "chain_id"), 1:4))
    if (isTRUE(parallel::detectCores(logical=FALSE) >= 4L)) {
      pids <- vapply(fit$chains, "[[", integer(1), "worker_pid")
      stopifnot(length(unique(pids)) == 4L)
    }
    comparison_methods <- if (i == 1L) c("pooled-pnar","pnar1","pnar2","poisson-lasso","sa-pgss") else competitors[i]
    cli(competitor,"--action=run",scenario,paste0("--method=",paste(comparison_methods,collapse=",")))
    for (method in c(gls_methods,comparison_methods)) {
      job <- readRDS(file.path(case_root,dirname(paths$path[1]),method,"job.rds"))
      entry <- if (method %in% gls_methods) gls else competitor
      expected <- experiment_source_digest(src,c("methods.R","workflow.R","study.R",entry))
      stopifnot(identical(job$identity$code,expected),!anyNA(expected))
      if (i == 1L && method %in% c("poisson-lasso", "sa-pgss")) {
        artifact <- if (method == "poisson-lasso") "validation.csv" else "sa-pgss-tuning.rds"
        stopifnot(identical(job$artifact_hashes, experiment_source_digest(file.path(rep_dir,method), artifact)),
                  "study1-benchmarks.R" %in% names(job$identity$external$files))
      }
    }
    input_hashes <- tools::md5sum(file.path(panels_root,paths$path))
    cli(competitor,"--action=report")
    stopifnot(file.exists(file.path(tmp,"reports", paste0(study_cases[i], ".html"))),
              identical(input_hashes, tools::md5sum(file.path(panels_root,paths$path))))
    jobs <- read.csv(file.path(case_root,"jobs.csv"))
    selected <- jobs[jobs$status=="complete",]
    stopifnot(setequal(selected$method,c(gls_methods,comparison_methods)),
              all(selected$replicate==1L),all(selected$panel_md5==paths$panel_md5[1]))
    pairs <- read.csv(file.path(case_root,"paired-replicates.csv"))
    stopifnot(any(pairs$method=="gls" & pairs$reference==competitors[i]) ||
              any(pairs$method==competitors[i] & pairs$reference=="gls"))
    cli(competitor,"--action=data",scenario)
    stopifnot(identical(read.csv(file.path(panels_root,"panels.csv")),paths))
    # A copied dataset and checksum from another replicate must also fail.
    from <- file.path(panels_root,dirname(paths$path[2]),c("panel.rds","panel-info.rds"))
    dest <- file.path(panels_root,dirname(paths$path[1]))
    stopifnot(all(file.copy(from,dest,overwrite=TRUE)))
    cli(competitor,"--action=run",scenario,paste0("--method=",competitors[i]),
        error="Saved panel belongs to a different study, condition, replicate, seed or profile")
  }
}
check_study_arms()
cat("Study 1 and 3 arm entry points, panel sharing, pairing, provenance and schedules passed.\n")
