divvy_main <- function(group, root, args) {
  if (any(!grepl("^--[a-z-]+=.+$", args))) stop("Use --option=value.")
  keys <- sub("^--([^=]+)=.*$", "\\1", args)
  if (anyDuplicated(keys) || any(!keys %in% c("action","profile","cores","results-dir","horizon")))
    stop("Repeated or unknown option.")
  opts <- setNames(sub("^--[^=]+=", "", args), keys)
  get <- function(key, default) if (key %in% keys) opts[[key]] else default
  action <- match.arg(get("action","plan"), c("plan","data","run","report"))
  mode <- match.arg(get("profile","full"), c("full","smoke"))
  if (action %in% c("plan","run") && !"cores" %in% keys)
    stop("Specify the CPU budget for this launcher with --cores=N (a positive integer).")
  horizon <- match.arg(get("horizon","both"),c("both","one-step","24h"))
  if (horizon=="both") {
    options <- args[keys!="horizon"]
    for (h in c("one-step","24h"))
      divvy_main(group,root,c(options,paste0("--horizon=",h)))
    return(invisible(NULL))
  }
  secondary <- horizon=="24h"
  cores <- get("cores","1")
  if (!grepl("^[1-9][0-9]*$", cores) || is.na(as.integer(cores))) stop("Invalid --cores.")
  cores <- as.integer(cores)
  seeds <- if (mode=="smoke") 20260911L else 20260911:20260915
  count_methods <- c("PNAR1","PNAR2","Ridge-PNAR2","Threshold-NAR")
  n_edges <- 24L
  parent <- path.expand(get("results-dir","~/bdynets-results"))
  if (!grepl("^(/|[A-Za-z]:/)", parent)) stop("--results-dir must be absolute.")
  out <- file.path(parent,if (secondary) "divvy-summer-24h" else "divvy-summer")
  root <- normalizePath(root)
  source(file.path(root,"../../results.R"),local=TRUE)
  folder <- divvy_competitor_path(out,"sa-PGSS")
  if (group=="glss") {
    jobs <- list(
      list(divvy_fit_path(out,"gls",TRUE),"retrospective","glss.R",c(root,"annual",mode)),
      list(divvy_fit_path(out,"gls"),"glss","glss.R",c(root,"reference",mode)))
  } else {
    jobs <- lapply(count_methods,function(method) list(divvy_competitor_path(out,method),method,"counts.R",c(root,method)))
    for (seed in seeds)
      for (model in c("Graph-WaveNet","STGCN"))
        jobs[[length(jobs)+1L]] <- list(divvy_competitor_path(out,model),paste(model,seed,sep="-"),"neural.R",
                                       c(root,model,seed,"reference",mode))
    for (j in seq_len(n_edges))
      jobs[[length(jobs)+1L]] <- list(folder,sprintf("sa-PGSS-edge-%02d",j),"counts.R",
                                     c(root,"sa-PGSS",j))
  }
  if (secondary) {
    if (group=="glss") jobs <- list(list(divvy_fit_path(out,"gls"),"glss","glss.R",c(root,"24h",mode)))
    jobs <- lapply(jobs,function(job) {
      job[[3]] <- file.path("24h",job[[3]])
      job
    })
  }
  total <- length(jobs)
  complete <- vapply(jobs,function(job) file.exists(file.path(job[[1]],paste0(job[[2]],".done"))),logical(1))
  for (job in jobs[complete]) {
    name <- job[[2]]
    expected <- if (name=="retrospective") c("smoothed-theta.csv","neighbor-effects.csv","GLSS-diagnostics.csv") else
      if (name=="glss") c("august-forecasts.csv","GLSS-distribution.rds","GLSS-diagnostics.csv") else
      if (startsWith(name,"sa-PGSS-edge-")) paste0(name,".rds") else paste0(name,".csv")
    paths <- file.path(job[[1]],expected)
    if (any(!file.exists(paths) | file.size(paths)==0)) stop("Missing or empty output for completed stage: ",name)
  }
  jobs <- jobs[!complete]
  workers <- min(cores,length(jobs))
  peak <- workers
  if (group=="glss" && workers>0L) {
    if (cores < 10L && action == "run" && mode == "full")
      stop("Divvy GLS uses ten concurrent chains per fit; specify --cores=10 or greater.")
    workers <- min(length(jobs),max(1L,cores %/% 10L))
    share <- min(cores,10L)
    peak <- workers*share
    for (i in seq_along(jobs)) jobs[[i]][[4]] <- c(jobs[[i]][[4]],share)
  }
  if (action == "data") {
    archive <- file.path(root,"divvy-summer-common-inputs.zip")
    edges <- read.csv(unz(archive,"edges.csv"))$Edge
    evaluation <- read.csv(unz(archive,"evaluation.csv"))
    times <- unique(evaluation$timestamp)
    stopifnot(length(edges)==24L,length(times)==168L,
              identical(evaluation$edge,rep(edges,168L)),
              identical(evaluation$timestamp,rep(times,each=24L)))
    source(file.path(root,"design.R"),local=TRUE)
    source(file.path(root,"annual-data.R"),local=TRUE)
    annual <- divvy_annual_data(root)
    cat("Verified",nrow(annual$Y),"annual workday slots with complete lags.\n")
    archives <- list.files(root,pattern="[.]zip$",full.names=TRUE)
    stopifnot(length(archives)==2L)
    print(tools::md5sum(archives))
    cat("Verified 4,032 evaluation cells. Shared input archives are bundled above.\n")
    return(invisible(NULL))
  }
  files <- c(list.files(root,pattern="\\.(R|zip|gz|csv)$",full.names=TRUE),
             file.path(root,"../../../../bdynets/R/rolling-neural-models.R"),
             file.path(root,"../../../experiments/directed-grid/benchmarks/sa_pgss_filter.R"))
  if (secondary) files <- c(files,list.files(file.path(root,"24h"),pattern="[.]R$",full.names=TRUE))
  stopifnot(all(file.exists(files)))
  spec <- list(mode=mode,seeds=seeds,hash=setNames(unname(tools::md5sum(files)),ifelse(dirname(files)==file.path(root,"24h"),paste0("24h/",basename(files)),basename(files))))
  if (group=="glss") {
    spec$count_model <- bdynets:::.gls_launcher_model()
    spec$selection <- bdynets:::.gls_launcher_selection()
  }
  manifest <- file.path(out,paste0(group,"-configuration.rds"))
  # Known releases differ in scheduling and storage. Preserve the old
  # manifest for resumes and joint reports when every scientific input matches.
  for (name in c(group,if (group=="glss") "competitors" else "glss")) {
    previous <- file.path(out,paste0(name,"-configuration.rds"))
    if (file.exists(previous)) {
      old <- readRDS(previous)
      compatible <- spec
      # Layout-only changes. Require the complete prior manifest to match.
      if (identical(compatible$hash[["score.R"]],"8558c875e0b17029e325a254233389c4"))
        compatible$hash["score.R"] <- "d05e0fb85f0add7273f005cd47d433c5"
      prior <- old$hash[["workstation-common.R"]]
      known <- c("e12148791a4d342794513ba033ca2e4f","b2add060754ce9918796f2ba50c7f639")
      if (prior %in% known) compatible$hash["counts.R"] <- "105359a783f09282ed2b3e5cc254b92d"
      if (prior %in% c(known,"34332a55b12578954ca188718dec18cc","dfdc43a88a1558122026edf57769d090","b6c9553b0e7294fbcf149d6d8ce2f064","d7f1afdacdebc4de5d3d73545bd081bb","71c2a6cdc76783e935cc3e17bf63816b","48ec3ee65b3e934c8abacfa2f97a3503"))
        compatible$hash["workstation-common.R"] <- prior
      # These releases share the frozen vanilla fit/score protocol. Only
      # the paired script digests below are equivalent for historical reuse.
      updated <- c("glss.R"="680310ca82dd8ac0b45e2f23df914a3a","24h/glss.R"="3fe878191726516408f329a9a47d3007","score.R"="d05e0fb85f0add7273f005cd47d433c5")
      legacy <- c("glss.R"="7e6dbdc2ed42640d64272b72b506fbc1","24h/glss.R"="7918742d1546571deb23fb893d5729d9",
                  "score.R"="02d5c87b8ddf3663eaca27f4553b5d46")
      for (key in intersect(names(updated), names(compatible$hash))) {
        if (identical(unname(compatible$hash[key]),unname(updated[key])) &&
            identical(unname(old$hash[key]),unname(legacy[key]))) compatible$hash[key] <- legacy[key]
      }
      if (identical(old,compatible)) spec <- old
    }
  }
  if (file.exists(file.path(out,"configuration.json")) ||
      (file.exists(manifest) && !identical(readRDS(manifest),spec))) stop("Choose a fresh output directory.")
  if (any(complete) && !file.exists(manifest)) stop("Completed stages have no configuration manifest in ",out)
  if (action %in% c("plan","run")) {
    cat(sprintf("Divvy %s (%s): %d cores requested, %d peak compute workers.\n",group,mode,cores,peak))
    cat(sprintf("%d of %d jobs pending in %s.\n",length(jobs),total,out))
    if (group=="glss") {
      cat("GLS count model:",spec$count_model,"\n")
      for (job in jobs) cat(sprintf("  %s: %s concurrent chains out of 10.\n",job[[4]][2],job[[4]][4]))
      if (length(jobs)>workers) cat("Fits run sequentially.\n")
    } else cat(sprintf("%d single-core jobs run concurrently; remaining jobs queue.\n",workers))
    if (!length(jobs)) cat("All expected stage markers and saved outputs verified; no fitting required.\n")
    else if (group=="glss") for (job in jobs) {
      cp <- file.path(job[[1]],"checkpoint","run.rds")
      if (file.exists(cp)) cat("  Existing sampler checkpoint:",cp,"\n")
    }
    if (action=="plan" || !length(jobs) && file.exists(file.path(out,"reports",paste0(group,"-august-comparison.csv"))))
      return(invisible(NULL))
  }
  if (action == "report") {
    if (!file.exists(manifest)) stop("Run the selected group before requesting its report.")
    score <- file.path(root, "score.R")
    status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c(score, root, out, group)))
    if (status != 0) stop("Scoring failed.")
    return(invisible(NULL))
  }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  saveRDS(spec,manifest)
  lib <- file.path(out,paste0(group,"-R-library"))
  dir.create(lib,showWarnings=FALSE)
  Sys.setenv(R_LIBS=paste(c(lib,.libPaths()),collapse=.Platform$path.sep),
             OPENBLAS_NUM_THREADS=1,OMP_NUM_THREADS=1,MKL_NUM_THREADS=1)
  run <- function(script,args,log="") {
    status <- system2(file.path(R.home("bin"),"Rscript"),shQuote(c(file.path(root,script),args)),
                      stdout=log,stderr=if (nzchar(log)) log else "")
    if (status!=0) stop(script," failed. ",log)
  }
  stage <- function(dir,name,script,args) {
    dir.create(dir,recursive=TRUE,showWarnings=FALSE)
    old <- setwd(dir)
    on.exit(setwd(old))
    marker <- paste0(name,".done")
    if (file.exists(marker)) return()
    message("Running ",dir,"/",name)
    run(script,args,file.path(dir,paste0(name,".log")))
    stopifnot(file.create(marker))
  }
  run("setup.R",c(root,lib))
  dispatch <- function(job) do.call(stage,job)
  if (workers <= 1L) {
    lapply(jobs,dispatch)
  } else {
    pool <- parallel::makePSOCKcluster(workers)
    tryCatch(parallel::parLapplyLB(pool,jobs,dispatch,chunk.size=1L),
             finally=parallel::stopCluster(pool))
  }
  if (group=="competitors") {
    edge <- lapply(seq_len(n_edges),function(j)
      readRDS(file.path(folder,sprintf("sa-PGSS-edge-%02d.rds",j))))
    times <- edge[[1]]$timestamp
    ids <- vapply(edge,`[[`,"","id")
    stopifnot(!anyDuplicated(ids),all(vapply(edge,function(x) identical(x$timestamp,times),logical(1))))
    field <- function(name) do.call(cbind,lapply(edge,function(x) x$dist[[name]]))
    prediction <- field("Prediction")
    colnames(prediction) <- ids
    write.csv(data.frame(timestamp=times,prediction),file.path(folder,"sa-PGSS.csv"),row.names=FALSE)
    saveRDS(list(timestamp=times,ids=unname(ids),lower=field("Lower95"),upper=field("Upper95"),
                 logprob=field("LogPredictive")),file.path(folder,"sa-PGSS-distribution.rds"))
    write.csv(do.call(rbind,lapply(edge,`[[`,"tuning")),file.path(folder,"sa-PGSS-tuning.csv"),row.names=FALSE)
  }
  run("score.R",c(root,out,group))
}
