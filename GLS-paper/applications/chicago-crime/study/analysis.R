chicago_draws <- function(fit) {
  cfg <- fit$control
  cid <- bdynets:::.gls_general_chain_ids(fit)
  ids <- bdynets:::.gls_general_draw_indices(cid,cfg$predictive_draws,
    bdynets:::method_seed("general prediction",paste("formal",fit$signal),cfg))
  stopifnot(all(table(cid[ids])==cfg$predictive_draws/cfg$n_chains))
  data.frame(draw=ids,chain=cid[ids])
}

# The existing parent script records the package binary and R database used
# for each fit. The compact records additionally bind portable sources, data,
# forecasting and DSS settings, so reports need no access to draw archives.
chicago_key <- function(id,settings,data,app,study) {
  paper <- dirname(dirname(app))
  source(file.path(paper,"R","package-library.R"),local=TRUE)
  scripts <- c(file.path(app,"gls",c("model.R","baseline.R","forecast.R")),
               file.path(study,c("design.R","analysis.R","identity.R")))
  if (id=="gls") scripts <- c(scripts,file.path(study,"projection.R"))
  list(schema=1L,id=id,selection=bdynets:::.gls_launcher_selection(),count_model=bdynets:::.gls_launcher_model(),settings=settings,inputs=data$hashes,
       package=gls_source_id(file.path(dirname(paper),"bdynets")),
       scripts=setNames(vapply(scripts,file_hash,"",USE.NAMES=FALSE),basename(scripts)))
}

# A completed compact record is sufficient for reporting on another computer.
chicago_read <- function(id,data,root,settings,app,study) {
  path <- file.path(fit_path(root,id),"compact")
  if (!file.exists(file.path(path,"complete.rds")))
    stop("Missing verified ",id," result in ",path,". Finish --action=run first.")
  meta <- readRDS(file.path(path,"complete.rds"))
  fp <- file.path(path,"result.rds")
  if (!identical(meta$key,chicago_key(id,settings,data,app,study)) ||
      !identical(meta$sha256,file_hash(fp)))
    stop("Compact result, source or settings mismatch in ",path)
  a <- readRDS(fp)
  dss <- bdynets:::.gls_launcher_selection()=="dss"
  wanted <- if (id=="gls") c("GLS",if (dss) "GLSS") else "Adaptive GLS"
  stopifnot(identical(names(a$forecasts),wanted),identical(names(a$identity),wanted))
  for (name in wanted) {
    z <- a$forecasts[[name]]
    check <- a$identity[[name]]$identity_check
    stopifnot(identical(dim(z$m),c(24L,552L)),all(is.finite(z$m)),all(is.finite(z$lp)),
              all(z$obs==data$raw[49:72,]),identical(colnames(z$obs),colnames(data$raw)),
              identical(z$dates,data$dates[49:72]),all(z$lo<=z$hi),length(z$means)==settings$chains,
              all(z$tq[1,]<=z$tq[2,]),check$mean_error<1e-8,check$chain_error<1e-8,
              check$log_error<1e-8,check$degree_one_error==0,
              max(abs(z$m-Reduce("+",z$means)/settings$chains))<1e-8)
  }
  if (id=="gls" && dss) {
    decision <- a$dss
    stopifnot(sum(decision$path$one_se)==1L,identical(decision$validation_rows,37:48),
              nrow(decision$terms)==6416L,all(decision$d[decision$terms$own]==1),
              length(decision$validation_ids)==settings$validation_draws)
    if (all(decision$d==1)) for (v in c("m","lp","lo","hi","tq","means"))
      stopifnot(identical(a$forecasts$GLS[[v]],a$forecasts$GLSS[[v]]))
  }
  a
}

chicago_fit <- function(id,root,settings,workers,app) {
  # The custom hierarchical baseline is injected into local R functions.
  # A Windows PSOCK worker would dispatch the generic package implementation.
  if (id=="adaptive_gls" && .Platform$OS.type=="windows") workers <- 1L
  rscript <- file.path(R.home("bin"),if (.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  args <- c("--vanilla",file.path(app,"gls/model.R"),paste0("--model=",id),
    paste0("--data=",app),paste0("--out=",root),paste0("--chains=",settings$chains),
    paste0("--iterations=",settings$iterations),paste0("--burn=",settings$warmup),
    paste0("--thin=",settings$thin),paste0("--workers=",workers),
    paste0("--seed=",settings$seed),paste0("--predictive-draws=",settings$predictive_draws))
  if (system2(rscript,shQuote(args))!=0L)
    stop("Parent process failed for ",id,". Inspect the error before resuming.")
}

chicago_traces <- function(id,fit,z,folder,settings) {
  n <- settings$chains
  disc <- matrix(bdynets::gls_read_general_draws(fit,"discount")$discount,ncol=n)
  occupancy <- do.call(rbind,lapply(seq_len(n),function(i) {
    values <- fit$control$discount_grid
    data.frame(chain=i,discount=values,frequency=vapply(values,function(d) mean(disc[,i]==d),0),
               transitions=sum(diff(disc[,i])!=0))
  }))
  diag <- z$diag
  if (id=="adaptive_gls") {
    it <- seq.int(settings$warmup+settings$thin,settings$iterations,by=settings$thin)
    rows <- lapply(seq_len(n),function(i)
      readRDS(file.path(folder,paste0("trace-",i,".rds")))[it,,drop=FALSE])
    extra <- do.call(rbind,lapply(c("sd_trend","sd_sin","sd_cos"),function(nm) {
      x <- do.call(cbind,lapply(rows,function(z) z[,nm]))
      data.frame(what=nm,mean=mean(x),sd=sd(x),rhat=as.numeric(posterior::rhat(x)),
                 ess=as.numeric(posterior::ess_bulk(x)),ess_tail=as.numeric(posterior::ess_tail(x)),
                 min_chain_mean=min(colMeans(x)),max_chain_mean=max(colMeans(x)))
    }))
    diag <- rbind(diag,extra)
    stopifnot(all(is.finite(extra$mean)),all(extra$mean>0))
  }
  list(diagnostics=diag,discount=occupancy)
}

# The fit fingerprint binds the controls, pair order and chunk index. The
# caller also verifies each indexed chunk against its original checksum.
chicago_screen <- function(folder,fit) {
  saved <- readRDS(file.path(folder,"amplitude-screen.rds"))
  screen <- saved$screen
  if (!identical(saved$inputs,file_hash(file.path(folder,"inputs.rds"))) ||
      !identical(saved$fit,file_hash(file.path(folder,"fit.rds"))) ||
      !identical(saved$sha256,object_hash(screen)) ||
      !identical(screen[names(fit$pairs)],fit$pairs))
    stop("Amplitude screen, fit or configuration mismatch in ",folder)
  screen
}

chicago_run <- function(id,data,root,settings,workers,app,study) {
  out <- file.path(fit_path(root,id),"compact")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  lock <- bdynets:::.gls_checkpoint_lock(file.path(out,"run.lock"))
  on.exit(filelock::unlock(lock))
  meta <- file.path(out,"complete.rds")
  if (file.exists(meta)) {
    chicago_read(id,data,root,settings,app,study)
    message("Verified completed ",id," results. Skipping.")
    return(invisible(NULL))
  }
  key <- chicago_key(id,settings,data,app,study)
  message(format(Sys.time()),"  Checking or fitting ",id)
  chicago_fit(id,root,settings,workers,app)
  folder <- fit_path(root,id)
  fit <- readRDS(file.path(folder,"fit.rds"))
  z <- readRDS(file.path(folder,"forecasts.rds"))
  stopifnot(identical(z$manifest,readRDS(file.path(folder,"inputs.rds"))),
            identical(fit$control,z$manifest$config),identical(fit$train_rows,1:36),
            identical(z$model,id),identical(dim(fit$X),dim(data$X)),
            max(abs(fit$X-data$X))<1e-10,all(fit$Y==data$raw[13:72,]),all(fit$graph$A==data$A),
            z$network_reconstruction<1e-7,all(z$obs==data$raw[49:72,]))
  # The model's draw store is never modified during postprocessing.
  for (ch in fit$chains) {
    a <- ch$draw_chunks
    stopifnot(a$n_saved==(settings$iterations-settings$warmup)/settings$thin,
              length(a$files)>0,length(a$files)==length(a$hashes),
              all(tools::md5sum(file.path(fit$draw_store$path,a$files))==a$hashes))
  }
  info <- chicago_traces(id,fit,z,folder,settings)
  draws <- chicago_draws(fit)
  label <- if (id=="gls") "GLS" else "Adaptive GLS"
  fc <- setNames(list(z),label)
  decision <- secondary <- NULL
  if (id=="gls" && key$selection=="dss") {
    dest <- file.path(root,"gls","glss")
    dir.create(dest,recursive=TRUE,showWarnings=FALSE)
    guard <- file.path(dest,"input.rds")
    signature <- list(key=key,parent=file_hash(file.path(folder,"fit.rds")))
    if (!file.exists(guard)) store_rds(signature,guard)
    if (!identical(signature,readRDS(guard))) stop("Projection inputs changed. Use a fresh results parent.")
    decision <- chicago_dss(fit,settings,dest)
    store_rds(decision,file.path(dest,"selection.rds"))
    chosen <- decision$path[decision$path$one_se,]
    message("GLSS retained ",chosen$n_selected_neighbors," neighbor terms (",chosen$n_pairs," directed pairs).")
    # Change the balanced draw subsets and the forecast RNG for a stability
    # diagnostic. Neither the selected weights nor the 2015 scores are retuned.
    replicate_fit <- fit
    replicate_fit$control$seed <- settings$seed + 1L
    message("Checking selection with a second balanced subset.")
    secondary <- chicago_dss(replicate_fit,settings,file.path(dest,"repeat"))
    stopifnot(!identical(decision$validation_ids,secondary$validation_ids))
    store_rds(secondary,file.path(dest,"sensitivity.rds"))
    fc$GLSS <- chicago_project(fit,z,decision)
    store_rds(fc$GLSS,file.path(root,"gls","glss","forecasts.rds"))
  }
  checks <- list()
  for (name in names(fc)) {
    message("Verifying forecast replay and neighbor sensitivity for ",name)
    if (name=="GLSS" && all(decision$d==1)) {
      checks[[name]] <- lapply(checks$GLS,function(x) {x$model <- "GLSS"; x})
    } else {
      d <- if (name=="GLSS") decision$d else NULL
      checks[[name]] <- chicago_identity(fit,fc[[name]],name,d,data$raw)
    }
  }
  screen <- if (key$selection=="amplitude") chicago_screen(folder,fit)
  ans <- list(screen=screen,forecasts=fc,identity=checks,dss=decision,secondary=secondary,draws=draws,
              diagnostics=info$diagnostics,discount=info$discount)
  fp <- file.path(out,"result.rds")
  store_rds(ans,fp)
  stopifnot(identical(key,chicago_key(id,settings,data,app,study)))
  store_rds(list(key=key,sha256=file_hash(fp)),meta)
  chicago_read(id,data,root,settings,app,study)
  message("Verified ",label," outputs in ",out)
  invisible(NULL)
}
