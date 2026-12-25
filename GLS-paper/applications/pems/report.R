# A partial report is useful before either arm runs. Only committed files
# enter comparisons, with the same ordered, masked test cells for every method.
pems_report <- function(out,panel,jobs) {
  source(file.path(scripts,"evaluation.R"),local=TRUE)
  folder <- file.path(out,"reports")
  dir.create(folder,showWarnings=FALSE)
  save <- function(x,name) write.csv(x,file.path(folder,paste0(name,".csv")),row.names=FALSE)
  x <- panel$workday
  te <- x$split$test
  k <- ncol(x$Y)
  ok <- as.vector(x$quality_mask[te,])
  obs <- as.vector(x$Y_raw[te,])
  status <- data.frame(job=jobs,complete=file.exists(file.path(vapply(jobs,function(id) job_path(out,id),""),"complete.rds")))
  save(status,"jobs")
  save(panel$history$dates,"history_dates")
  samples <- do.call(rbind,lapply(names(x$split),function(period) {
    rows <- x$split[[period]]
    data.frame(period=period,start=x$time_labels[min(rows)],end=x$time_labels[max(rows)],
               rows=length(rows),valid=sum(x$quality_mask[rows,]))
  }))
  save(samples,"split")
  frames <- diagnostics <- list()
  rates <- NULL
  for (job in status$job[status$complete]) {
    dest <- job_path(out,job)
    is_gls <- job %in% c("adaptive_gls","gls")
    paths <- file.path(dest,c("predictions.csv",if (is_gls) c("fit.rds","diagnostics.csv")))
    if (job=="adaptive_gls" && file.exists(file.path(dest,"acceptance.csv")))
      paths <- c(paths,file.path(dest,"acceptance.csv"))
    if (!identical(unname(tools::md5sum(paths)),readRDS(file.path(dest,"complete.rds"))))
      stop("Output changed after completion: ",job)
    z <- read.csv(paths[1])
    if (length(paths)==4L) rates <- read.csv(paths[4])
    z <- z[z$period=="test",]
    if (is_gls) {
      diagnostics[[job]] <- read.csv(paths[3])
      z$model <- if (job=="gls") "Vanilla GLS" else "Adaptive GLS (5wd)"
    }
    for (m in unique(z$model)) {
      f <- z[z$model==m,]
      stopifnot(identical(as.integer(f$row),rep(te,k)),
                identical(as.integer(f$series),rep(seq_len(k),each=length(te))),
                identical(f$timestamp,x$time_labels[f$row]),identical(f$valid,ok),
                all(f$observed[ok]==obs[ok]),all(f$level==.95),
                all(is.finite(f$log_score[ok])),all(is.finite(f$mean_intensity[ok])),
                all(f$count_lower[ok]<=f$count_upper[ok]))
      f$station <- x$series_labels[f$series]
      frames[[m]] <- f
    }
  }
  html_table <- function(df) {
    for (j in which(vapply(df,is.double,logical(1)))) df[[j]] <- sprintf("%.4f",df[[j]])
    row <- function(v,tag) paste0("<tr>",paste0("<",tag,">",v,"</",tag,">",collapse=""),"</tr>")
    c("<table>",row(names(df),"th"),apply(df,1,row,tag="td"),"</table>")
  }
  html <- c('<!doctype html><meta charset="utf-8"><title>Orange County PeMS forecasts</title>',
    '<style>body{max-width:1060px;margin:4% auto;font:16px system-ui;color:#193548}td,th{padding:6px 10px;text-align:right;border-bottom:1px solid #ddd}th{background:#edf3f3}td:first-child{text-align:left}</style>',
    "<h1>Orange County PeMS forecasts</h1>",
    sprintf("<p>%s profile &middot; %d detectors &middot; %d valid test counts</p>",panel$identity$profile,k,sum(ok)),
    "<p>Adaptive GLS partially pools detector-specific calendar coefficients and shares a slope on the transformed five-workday mean at the same 15-minute slot.</p>",
    if ("nb_size" %in% diagnostics[["adaptive_gls"]]$parameter)
      "<p>Adaptive GLS samples one global negative binomial size. Predictive intervals and log scores integrate over the paired intensity and size draws.</p>",
    html_table(samples),"<h2>Job status</h2>",html_table(status))
  if (length(frames)) {
    data <- do.call(rbind,frames)
    score <- function(f) {
      s <- score_frames(f)
      s$NLPD <- -s$Log_score
      s$Coverage95_pct <- 100*s$Coverage95
      s[order(s$RMSE),c("Method","Cells","RMSE","MAE","NLPD","Coverage95_pct","Width95")]
    }
    s <- score(data)
    save(s,"comparison95")
    by_group <- function(g) do.call(rbind,lapply(split(data,g),function(f)
      cbind(group=g[match(rownames(f)[1],rownames(data))],score(f))))
    save(by_group(substr(data$timestamp,1,10)),"by_date")
    save(by_group(data$station),"by_station")
    html <- c(html,"<h2>Rolling one-step test forecasts</h2>",html_table(s),
      "<p>Lower RMSE, MAE and NLPD are better. Compare 95% coverage with interval width. PNAR and the neural networks use Poisson scores at their forecast means.</p>",
      '<p><a href="by_date.csv">By date</a> &middot; <a href="by_station.csv">By detector</a></p>')
    print(s,row.names=FALSE)
  }
  if (length(diagnostics)) {
    d <- do.call(rbind,diagnostics)
    save(d,"diagnostics")
    html <- c(html,"<h2>Chain diagnostics</h2>",
      "<p>Check R-hat above 1.01, bulk ESS below 400, undefined values and frozen chains before drawing conclusions. Frozen chains have no detectable within-chain change in the retained statistic.</p>",
      html_table(d))
  }
  if (!is.null(rates)) {
    save(rates,"acceptance")
    html <- c(html,"<h2>Adaptive GLS acceptance</h2>",
      "<p>Joint and detector acceptance rates exclude warmup. The pCN step is fixed after warmup. Shift acceptance includes warmup.</p>",
      html_table(rates))
  }
  path <- file.path(folder,"pems.html")
  writeLines(html,path)
  message("Wrote ",path)
}
