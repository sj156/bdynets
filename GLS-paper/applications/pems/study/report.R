pems_csv <- function(table,path) {
  bdynets::bdynets_atomic_write(path,function(tmp) write.csv(table,tmp,row.names=FALSE,na="NA"))
}

pems_write_audit <- function(root,audit,settings) {
  dir <- file.path(root,"reports","study")
  dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  for (k in c("split","network","segments","morning437"))
    pems_csv(audit[[k]],file.path(dir,paste0(k,".csv")))
  pems_csv(settings,file.path(dir,"settings.csv"))
  dir
}

pems_metrics <- function(z) {
  # Method and station labels are attached before excluding missing targets.
  z <- z[z$valid,]
  if (!nrow(z)) return(data.frame(cells=0L,sites=0L,RMSE=NA_real_,MAE=NA_real_,NLPD=NA_real_,
                                 coverage95=NA_real_,width95=NA_real_))
  err <- z$mean_intensity-z$observed
  data.frame(cells=nrow(z),sites=length(unique(z$series)),RMSE=sqrt(mean(err^2)),MAE=mean(abs(err)),
             NLPD=-mean(z$log_score),coverage95=mean(z$observed>=z$count_lower & z$observed<=z$count_upper),
             width95=mean(z$count_upper-z$count_lower))
}

pems_tables <- function(z,name,x,audit,pilot) {
  z <- z[z$period=="test",]
  test <- x$split$test
  k <- ncol(x$Y)
  idx <- cbind(z$row,z$series)
  stopifnot(identical(as.integer(z$row),rep(test,k)),
            identical(as.integer(z$series),rep(seq_len(k),each=length(test))),
            identical(z$timestamp,x$time_labels[z$row]),all(z$valid==x$quality_mask[idx]),
            all(z$observed[z$valid]==x$Y_raw[idx][z$valid]),all(z$level==.95),
            all(is.finite(z$log_score[z$valid])),all(is.finite(z$mean_intensity)),
            all(z$count_lower<=z$count_upper))
  z$model <- name
  z$segment <- x$graph$edges$segment_id[z$series]
  z$day <- substr(z$timestamp,1,10)
  z$clean <- audit$clean_history[idx]
  slot <- substr(z$timestamp,12,16)
  z$morning <- slot >= "06:00" & slot < "09:00"
  subsets <- list(All=rep(TRUE,nrow(z)),Morning=z$morning,"Clean history"=z$clean)
  if (k==184L) subsets[["Pilot targets"]] <- z$series %in% pilot
  scores <- do.call(rbind,lapply(names(subsets),function(scope)
    data.frame(model=name,scope=scope,pems_metrics(z[subsets[[scope]],]))))
  if (k==184L) stopifnot(scores$cells[scores$scope=="Pilot targets"]==3455L)
  by_date <- do.call(rbind,lapply(unique(z$day),function(d)
    data.frame(model=name,day=d,pems_metrics(z[z$day==d,]))))
  by_station <- do.call(rbind,lapply(split(z,z$segment),function(group)
    data.frame(model=name,segment=group$segment[1],pems_metrics(group))))
  stopifnot(nrow(by_station)==k,sum(by_station$cells)==sum(z$valid),
            sum(by_date$cells)==sum(z$valid),sum(by_station$cells>0)==audit$network$test_detectors)
  list(scores=scores,by_date=by_date,by_station=by_station,cells=z)
}

pems_study_report <- function(root,panel,study,audit,settings) {
  if (!rmarkdown::pandoc_available()) stop("Install Pandoc to render the PeMS report.")
  source(file.path(dirname(study),"data.R"),local=TRUE)
  pilot <- pems_profile("pilot")$sites
  x <- panel$workday
  ss <- pems_glss(root,panel,study)
  fc <- list("GLS"=pems_parent(root,"gls"),"Adaptive GLS"=pems_parent(root,"adaptive_gls"),
             "GLSS"=ss$forecast)
  cases <- lapply(names(fc),function(name) pems_tables(fc[[name]],name,x,audit,pilot))
  dest <- pems_write_audit(root,audit,settings)
  tables <- lapply(names(cases[[1]]),function(k) do.call(rbind,lapply(cases,"[[",k)))
  names(tables) <- names(cases[[1]])
  tables$dss <- ss$selection$path
  tables$terms <- ss$selection$terms
  tables$validation <- data.frame(timestamp=x$time_labels[x$split$validation],
    valid=rowSums(x$quality_mask[x$split$validation,]),ss$selection$loss)
  names(tables$validation)[-(1:2)] <- paste0("candidate_",tables$dss$candidate)
  frames <- lapply(c("gls","adaptive_gls"),function(id) {
    diag <- read.csv(file.path(fit_path(root,id),"diagnostics.csv"))
    diag$model <- if (id=="gls") "GLS" else "Adaptive GLS"
    diag
  })
  tables$diagnostics <- do.call(rbind,frames)
  tables$acceptance <- read.csv(file.path(fit_path(root,"adaptive_gls"),"acceptance.csv"))
  main <- subset(tables$scores,scope=="All")
  stopifnot(all(main$cells==panel$config$cells),nrow(main)==3L,
            max(abs(colMeans(ss$selection$loss)-tables$dss$validation_loss))<1e-10)
  if (settings$profile=="pilot" && settings$seed==20260904L) {
    old <- read.csv(file.path(dirname(study),"pilot-results","comparison95.csv"))
    ii <- match(c("Vanilla GLS","Adaptive GLS (5wd)"),old$Method)
    tables$archive_check <- data.frame(model=main$model[1:2],
      RMSE_delta=main$RMSE[1:2]-old$RMSE[ii],MAE_delta=main$MAE[1:2]-old$MAE[ii],
      NLPD_delta=main$NLPD[1:2]-old$NLPD[ii],
      coverage_delta=main$coverage95[1:2]-old$Coverage95_pct[ii]/100,
      width_delta=main$width95[1:2]-old$Width95[ii])
  }
  for (k in names(tables)) pems_csv(tables[[k]],file.path(dest,paste0(k,".csv")))
  rmarkdown::render(file.path(study,"PeMS.Rmd"),output_dir=dest,
    intermediates_dir=tempdir(),params=list(path=dest),quiet=TRUE,
    envir=new.env(parent=globalenv()))
  print(main,row.names=FALSE)
  message("Open ",file.path(dest,"PeMS.html"))
}
