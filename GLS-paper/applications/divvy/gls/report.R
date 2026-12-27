# No hooks to estimation. Complete archived jobs are read and checked, never resumed.
divvy_pairs <- function(records,jobs) {
  comparisons <- list(c("adaptive","dynamic-graph"))
  ans <- list()
  for(group in unique(paste(jobs$window,jobs$horizon))) {
    ix <- jobs[paste(jobs$window,jobs$horizon)==group & jobs$window!="annual",]
    for(pair in comparisons) {
      if(!all(pair %in% ix$model)) next
      keys <- ix$job[match(pair,ix$model)]
      a <- records[[keys[1]]]$result$forecasts
      b <- records[[keys[2]]]$result$forecasts
      stopifnot(identical(a[,1:5],b[,1:5]))
      for(scope in c("all","e01")) {
        take <- which(scope=="all" | a$route=="e01")
        day <- substr(a$time[take],1,10)
        err <- function(z) (z$mean-z$observed)[take]
        daily <- function(v) as.vector(tapply(v,day,mean))
        u <- daily(abs(err(a))-abs(err(b)))
        v <- daily((a$nlpd-b$nlpd)[take])
        r <- daily(err(a)^2)
        s <- daily(err(b)^2)
        n <- length(u)
        # Resample whole weekdays together, with four to five blocks per test month.
        set.seed(1927L+n)
        boot <- replicate(2000L, {
          starts <- sample.int(n,ceiling(n/5),replace=TRUE)
          i <- (as.vector(outer(0:4,starts-1L,"+"))[seq_len(n)]%%n)+1L
          c(mean(u[i]),sqrt(mean(r[i]))-sqrt(mean(s[i])),mean(v[i]))
        })
        limits <- t(apply(boot,1,quantile,c(.025,.975)))
        # Include every A/B chain combination. These are sensitivity ranges.
        models <- grep("^mean_chain",names(a),value=TRUE)
        closs <- function(z) vapply(models,function(k)mean(abs(z[[k]][take]-z$observed[take])),0.0)
        bounds <- range(outer(closs(a),closs(b),"-"))
        ans[[length(ans)+1L]] <- data.frame(window=ix$window[1],horizon=ix$horizon[1],
          scope=scope,left=pair[1],right=pair[2],days=n,
          metric=c("MAE","RMSE","NLPD"),delta=c(mean(u),sqrt(mean(r))-sqrt(mean(s)),mean(v)),
          lower=limits[,1],upper=limits[,2],days_lower=c(sum(u<0),sum(r<s),sum(v<0)),
          min_chain_delta=c(bounds[1],NA,NA),max_chain_delta=c(bounds[2],NA,NA))
      }
    }
  }
  do.call(rbind,ans)
}

divvy_report <- function(p,jobs,root,datadir,parents) {
  records <- list()
  jobs$status <- "missing"
  for(i in seq_len(nrow(jobs))) {
    job <- jobs[i,setdiff(names(jobs),"status"),drop=FALSE]
    paths <- c(file.path(study_job_path(parents,job),"compact"),
               file.path(parents,job$job,"compact"))
    hit <- paths[file.exists(file.path(paths,"complete.rds"))]
    if(length(hit)>1L) stop("Overlapping job: ",job$job)
    if(length(hit)==0L) next
    r <- check_result(hit,case_key(job,datadir),job)
    if(job$window!="annual") {
      d <- divvy_data(p,job$window,job$horizon,job$model)
      x <- r$result$forecasts
      stopifnot(identical(x$time,rep(d$times[d$test],24L)),
        identical(x$origin,rep(d$origin,24L)),identical(x$route,rep(colnames(d$Y),each=length(d$test))),
        all(x$observed==as.vector(d$Y[d$test,])))
    }
    records[[job$job]] <- r
    jobs$status[i] <- "verified"
  }
  out <- file.path(root,"reports")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  # Replace the report as a unit by requiring a new directory for a different scope.
  if(file.exists(file.path(out,"jobs.csv"))) {
    old <- read.csv(file.path(out,"jobs.csv"))
    if(!setequal(old$job,jobs$job) || !all(old$job[old$status=="verified"] %in% names(records)))
      stop("Choose a separate --results-dir for a different report scope or a smaller return.")
  }
  csv(jobs,file.path(out,"jobs.csv"))
  if(!length(records)) stop("No verified jobs. See jobs.csv.")
  tables <- list()
  for(field in unique(unlist(lapply(records,function(r) names(r$result))))) {
    tables[[field]] <- do.call(rbind,lapply(records,function(r) {
      z <- r$result[[field]]
      if(is.null(z)) return(NULL)
      cbind(r$meta$job[rep(1,nrow(z)),c("job","model","window","horizon")],z)
    }))
  }
  complete <- jobs[jobs$status=="verified",]
  tables$paired <- divvy_pairs(records,complete)
  tables$cost <- do.call(rbind,lapply(records,function(z) {
    m <- z$meta
    data.frame(job=m$job$job,train=m$n_train,test=m$n_test,terms=m$n_terms,
       system=m$machine[1],fit_or_resume_sec=m$dispatch_seconds,
       sum_chain_seconds=if(all(is.na(m$chain_seconds))) NA_real_ else sum(m$chain_seconds))
  }))
  if(is.null(tables$screen) && !is.null(tables$scores)) {
    # The summer selection predated these fits. The identity projection gives
    # exactly the same distribution. Reuse GLS scores without new Monte Carlo noise.
    a <- tables$scores[tables$scores$model=="dynamic-graph",,drop=FALSE]
    if(nrow(a)) {
      a$model <- "GLSS"
      tables$scores <- rbind(tables$scores,a)
    }
  }
  if(!is.null(tables$dss_path)) {
    path <- tables$dss_path
    tables$dss_sensitivity <- do.call(rbind,lapply(c(.01,.025,.05,.10),function(level) {
      feasible <- path[path$relative_squared_error<=level,]
      pick <- feasible[which.min(feasible$n_selected),]
      data.frame(tolerance=level,terms=pick$n_selected,pairs=pick$n_pairs,
                 incoming=pick$n_cross,unweighted=pick$relative_squared_error,
                 weighted=pick$weighted_relative_error)
    }))
  }
  for(field in names(tables)) csv(tables[[field]],file.path(out,paste0(field,".csv")))
  # Historical summaries remain separate from every new profile.
  history <- file.path(out,"history")
  divvy_audit(history)
  out <- normalizePath(out)
  rmarkdown::render("Divvy.Rmd",output_dir=out,intermediates_dir=tempdir(),quiet=TRUE,
     params=list(path=out),envir=new.env(parent=globalenv()))
  message(length(records)," of ",nrow(jobs)," requested jobs verified. ",file.path(out,"Divvy.html"))
}
