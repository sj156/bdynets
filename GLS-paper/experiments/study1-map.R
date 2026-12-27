# Fit all three map specifications with the same count likelihood.
Sys.setenv(OMP_NUM_THREADS=1, VECLIB_MAXIMUM_THREADS=1, OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1)
entry <- normalizePath(gsub("~+~"," ",sub("^--file=", "", grep("^--file=", commandArgs(FALSE),value=TRUE)), fixed=TRUE))
paper <- dirname(dirname(entry))
here <- file.path(paper,"experiments")
design <- file.path(here,"01-graph-error")
archive <- file.path(paper,"manuscript","inputs","study1-scores.csv")
args <- commandArgs(TRUE)
if (length(args) < 2L) stop("Usage: study1-map.R plan|check|run|report ROOT [first:last] [cores]")
action <- match.arg(args[1],c("plan","check","run","report"))
out <- file.path(path.expand(args[2]),"study1-map")
bounds <- if(length(args)>2L) as.integer(strsplit(args[3],":",fixed=TRUE)[[1]]) else c(1L,50L)
cores <- if(length(args)>3L) as.integer(args[4]) else 12L
stopifnot(length(bounds) %in% 1:2,all(bounds %in% 1:50),all(diff(bounds)>=0),cores>=1L)
reps <- seq.int(bounds[1L],tail(bounds,1L))
case <- "01-graph-error"
sha <- function(x) digest::digest(x,algo="sha256")
hash_file <- function(f) digest::digest(file=f,algo="sha256")
# Verify the Git LF content even on Windows checkouts with autocrlf.
archive_bytes <- readBin(archive, "raw", file.size(archive))
canonical <- charToRaw(gsub("\r\n","\n",rawToChar(archive_bytes),fixed=TRUE))
stopifnot(digest::digest(canonical,algo="sha256",serialize=FALSE)=="96bf6cb734bfc00b6d80f63c79c27a59de2559e49d363650f5230cb0ccb8b4d8")
# Load the same study setup as the standard driver, including the method RNG order.
for (f in c("designs.R","methods.R","workflow.R")) source(file.path(here,f))
spec <- experiment_catalog[[case]]
runtime <- list(R=R.version.string, platform=R.version$platform, rng=RNGkind(),
  packages=vapply(c("bdynets","BayesLogit","posterior","Rcpp"),function(p) as.character(packageVersion(p)), ""),
  binary=unname(vapply(list.files(file.path(find.package("bdynets"),c("R","libs")),
    recursive=TRUE,full.names=TRUE), hash_file,"")),
  source=unname(vapply(c(entry,file.path(here,c("designs.R","methods.R","fit-workflow.R")),
    file.path(design,c("design.R","neighbor-recovery.R")),archive),hash_file,"")))
arch <- read.csv(archive)
prefix <- function(rep,arm) file.path(out,sprintf("rep-%03d",rep),arm)
panel <- function(rep) {
  seed <- experiment_panel_seed(case,"full",rep,200426L)
  d <- spec$generator("T50-error25","full",seed)
  good <- spec$generator("T50-error0","full",seed)
  stopifnot(identical(d$Y,good$Y),identical(d$pre_history,good$pre_history),
    identical(d$true_A,good$graph$A),sum(d$true_A!=d$graph$A)==10L, d$graph_error==.25,
    all(rowSums(d$true_A)==rowSums(d$graph$A)),all(colSums(d$true_A)==colSums(d$graph$A)))
  # Check pairing against the saved, deterministic pooled-PNAR forecast scores.
  for (map in c("T50-error0","T50-error25")) {
    p <- if(map=="T50-error0") good else d
    pn <- bdynets::gls_pnar_forecast(p$Y,p$graph,p$covariates,p$split$train,p$split$test,
      pooled=TRUE,standardize=FALSE,pre_history=p$pre_history)
    m <- forecast_metrics(p,pn)
    a <- arch[arch$replicate==rep & arch$scenario==map & arch$method=="pooled-pnar",]
    stopifnot(nrow(a)==6L,max(abs(m$value-a$value[match(m$metric,a$metric)]))<1e-10)
  }
  list(correct=good,displaced=d,seed=seed+311L*match("gls",spec$methods))
}
configure <- function(seed) {
  # Match the original pre-hybrid blocked sampler and the manuscript chain budget.
  do.call(bdynets::gls_control,c(list(profile="default",backend="cpp", selection=bdynets:::.gls_launcher_selection(), nb_size_prior=bdynets:::.gls_launcher_prior(), dss_weight="fisher",seed=seed,parallel_chains=TRUE,
    progress_every=1000L,affinity_model="fixed",predictive_draws=600L,discount_grid=study1_paper_discounts,
    discount_update="collapsed",local_prior_refresh=TRUE,global_scale_interweave=TRUE,
    global_scale_transport=TRUE,hybrid_sampler=FALSE), experiment_chain_schedule(case,"full")))
}
weights <- function(p,neutral) {
  pairs <- bdynets::gls_all_pairs(p$graph)
  cross <- pairs$target!=pairs$source
  if(neutral) pairs$affinity[cross] <- exp(mean(log(pairs$affinity[cross])))
  stopifnot(sum(cross)==380L,abs(mean(log(pairs$affinity)))<1e-12)
  pairs
}
run_one <- function(rep,arm="neutral",workers=4L) {
  where <- prefix(rep,arm)
  dir.create(where,recursive=TRUE,showWarnings=FALSE)
  lock <- filelock::lock(file.path(where,"job.lock"),timeout=0)
  if(is.null(lock)) stop("Job already owned: ", where)
  on.exit(filelock::unlock(lock))
  z <- panel(rep)
  p <- if(arm %in% c("correct","replay")) z$correct else z$displaced
  cfg <- configure(z$seed)
  if (arm=="replay") cfg$nb_size_prior <- NULL  # Historical check only.
  pairs <- weights(p,arm=="neutral")
  if(arm=="neutral") stopifnot(isTRUE(all.equal(pairs$affinity,weights(z$correct,TRUE)$affinity,tolerance=1e-14)))
  identity <- list(rep=rep,arm=arm,panel=sha(z),cfg=cfg,runtime=runtime)
  file <- file.path(where,"result.rds")
  cp <- file.path(where,"chains")
  manifest <- file.path(where,"identity.rds")
  if (file.exists(manifest)) {
    if (!identical(readRDS(manifest),identity)) stop("Changed job identity: ",where)
  } else save_atomic(identity,manifest)
  fresh <- !file.exists(file)
  if (fresh) {
    if (ps::ps_disk_usage(where)$available < 16*1024^3) stop("Disk guard: less than 16 GiB free")
    start <- Sys.time()
    message(format(start),"  ",arm," ",rep," starts")
    fit <- bdynets::gls_fit_general(p$Y,p$graph,p$covariates,p$split$train,
      pre_history=p$pre_history,pairs=pairs,control=cfg,label="gls",
      checkpoint_dir=cp,checkpoint_every=500L,chunk_size=250L,max_workers=workers,
      resume=file.exists(file.path(cp,"run.rds")))
    index <- lapply(fit$chains, `[[`, "draw_chunks")
    # Keep the package's draw store intact. Its prediction view carries
    # the discount evolution and the final reference mean and variance.
    stopifnot(identical(fit$control$factor_evolution, "discount"),
              all(vapply(index, function(x) x$n_saved == cfg$n_iter-cfg$burn_mcmc, logical(1))))
    draws <- bdynets::gls_read_general_draws(fit,c("B","L","beta_path"),
      max_draws=600L,seed=z$seed)
    trajectory <- crossprod(draws$beta_path[,,1L],draws$L[,,1L])/nrow(draws$B)
    trajectory <- sweep(trajectory,2,colMeans(draws$B),"+")
    screen <- bdynets::gls_screen(fit)
    prob <- screen$exceedance_probability
    selected <- screen$selected
    pred <- predict(fit,p$split$test,conditioning_rows=p$split$validation,
      d=rep.int(1,nrow(pairs)),label="paired test forecast")
    fc <- bdynets::gls_count_mixture_forecast(pred$lambda,p$Y[p$split$test,],nb_size=pred$nb_size,draws=pred$y)
    scores <- rbind(forecast_metrics(p,fc),
      study1_neighbor_recovery(p,pairs,trajectory,selected,fit$scaler$scale))
    scenario <- switch(arm,replay="T50-error0",correct="T50-error0",displaced="T50-error25",neutral="neutral")
    scores <- data.frame(case=case,scenario=scenario,replicate=rep,method="gls",scores)
    message(format(Sys.time()),"  ",arm," ",rep," scoring and diagnostics")
    view <- getFromNamespace(".gls_general_diagnostic_view","bdynets")(fit)
    diag <- getFromNamespace("basic_convergence","bdynets")(view,fit$signal,cfg)
    diag$Converged <- diag$PassRhat & diag$PassESS
    record <- list(identity=identity,replicate=rep,scores=scores,diagnostics=diag,
      forecast=fc[c("mean","lower","upper","logprob")],indices=index,
      screen=data.frame(pairs,prob,selected),trace=data.frame(chain=view$chain_id,tau=view$tau,rms=view$network_rms),
      elapsed=as.numeric(difftime(Sys.time(),start,units="secs")))
    save_atomic(list(value=record,hash=sha(record)),file)
  }
  stored <- readRDS(file)
  x <- stored$value
  stopifnot(identical(sha(x),stored$hash),identical(x$identity,identity),
    nrow(x$scores)==28L,all(is.finite(x$scores$value[x$scores$window=="all"])),
    nrow(x$diagnostics)==1223L + as.integer(!is.null(cfg$nb_size_prior)),
    ("nb_size" %in% x$diagnostics$Parameter)==(!is.null(cfg$nb_size_prior)),all(is.finite(x$forecast$mean)),nrow(x$screen)==400L)
  if(fresh) stopifnot(identical(record,x))
  if (arm=="replay" && rep==1L) {
    saved <- subset(arch,scenario=="T50-error0" & replicate==1 & method=="gls")
    check <- merge(saved,x$scores,by=c("window","metric","cells"))
    if(nrow(check)!=28L || !isTRUE(all.equal(check$value.x,check$value.y,tolerance=1e-8)))
      stop("Correct-map replay differs from archived results. Preserving all draws.")
  }
  getFromNamespace(".gls_study_retire_chunks","bdynets")(cp,file,hash_file(file),x$indices)
  message(format(Sys.time()),"  ",arm," ",rep," verified. Diagnostic flags: ",sum(!x$diagnostics$Converged))
  invisible(TRUE)
}
if(action=="plan") {
  panel(1L)
  print(table(weights(panel(1L)$correct, TRUE)$affinity))
  message(3L*length(reps)," ", bdynets:::.gls_launcher_model(), " fits (correct, displaced, neutral), four chains of 17,000, 2,000 warmup.")
} else if(action=="check") {
  run_one(1L,"replay",min(cores,4L))
  a <- subset(arch,scenario=="T50-error0" & replicate==1 & method=="gls")
  b <- readRDS(file.path(prefix(1L,"replay"),"result.rds"))$value$scores
  replay <- merge(a,b,by=c("case","scenario","replicate","method","window","metric","cells"),
                  suffixes=c("_saved","_replay"))
  stopifnot(nrow(replay)==28L)
  write_table(replay,file.path(out,"replay.csv"))
  print(replay[replay$window=="all",c("metric","value_saved","value_replay")])
} else if(action=="run") {
  jobs <- min(length(reps),max(1L,cores%/%4L))
  worker <- function(r) {
    tryCatch({
      for (arm in c("correct","displaced","neutral")) run_one(r,arm,workers=min(cores,4L))
      TRUE
    },error=function(e) {
      message("Stopped at replicate ",r,": ",conditionMessage(e))
      stop(e)
    })
  }
  if (jobs==1L) invisible(lapply(reps,worker)) else {
    pool <- parallel::makePSOCKcluster(jobs,outfile="")
    tryCatch({
      parallel::clusterExport(pool,c("here","runtime","case","arch","out","cores","entry","design",
        "paper","archive","spec","panel","weights","configure","run_one","sha","hash_file","prefix",
        "study1_neighbor_recovery","forecast_metrics","coefficient_metrics","save_atomic","worker",
        "experiment_panel_seed","experiment_chain_schedule","study1_paper_discounts",
        "study1_design_version","study1_lag1_panel","panel_split","copula_poisson","network_graph","swap_graph"))
      parallel::clusterCall(pool,function(paths) {.libPaths(paths);loadNamespace("bdynets");TRUE},.libPaths())
      invisible(parallel::parLapplyLB(pool,reps,worker,chunk.size=1L))
    },finally=parallel::stopCluster(pool))
  }
} else {
  source(file.path(design,"report.R"))
  read_arm <- function(r,arm,z) {
    path <- file.path(prefix(r,arm),"result.rds")
    if(!file.exists(path)) return(NULL)
    job <- readRDS(path)
    expected <- list(rep=r,arm=arm,panel=sha(z),cfg=configure(z$seed),runtime=runtime)
    stopifnot(identical(job$value$identity,expected),identical(sha(job$value),job$hash),
              identical(job$value$replicate,r))
    job$value
  }
  records <- lapply(reps,function(r) {
    z <- panel(r)
    fits <- lapply(c("correct","displaced","neutral"),read_arm,r=r,z=z)
    if(any(vapply(fits,is.null,logical(1)))) return(NULL)
    list(replicate=r,scores=fits[[3]]$scores,
         matched=rbind(fits[[1]]$scores,fits[[2]]$scores),
         diagnostics=do.call(rbind,lapply(fits,`[[`,"diagnostics")))
  })
  records <- Filter(Negate(is.null),records)
  if(!length(records)) stop("No complete GLS map comparisons.")
  map_report(do.call(rbind,lapply(records,`[[`,"matched")),records,file.path(out,"reports"))
}
