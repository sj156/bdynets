# For the conditional comparison, quantify whether one group's squared
# errors dominate. Retain all groups for the declared headline analysis.
chicago_influence <- function(cells) {
  do.call(rbind,lapply(split(cells,cells$model),function(z) {
    sq <- rowsum(cbind(full=(z$full_mean-z$observed)^2,
                       averaged=(z$averaged_mean-z$observed)^2),z$group)
    stopifnot(nrow(sq)==552L,all(table(z$group)==12L))
    gap <- sq[,1]-sq[,2]
    j <- which.max(abs(gap))
    total <- colSums(sq)
    omit <- sqrt(pmax(0,total[1]-sq[,1])/6612)-sqrt(pmax(0,total[2]-sq[,2])/6612)
    data.frame(model=z$model[1],group=if (max(abs(gap))<1e-10) NA_integer_ else as.integer(rownames(sq)[j]),
               fraction_abs_change=if (max(abs(gap))<1e-10) NA_real_ else abs(gap[j])/sum(abs(gap)),
               omit_RMSE=omit[j],min_omit_RMSE=min(omit),max_omit_RMSE=max(omit))
  }))
}

chicago_stability <- function(v) {
  keep <- function(d) !d$terms$own & d$terms$retained
  m <- keep(v$dss)
  r <- keep(v$secondary)
  tab <- do.call(rbind,lapply(list(v$dss,v$secondary),function(x)
    x$path[x$path$one_se,c("type","n_selected_neighbors","n_pairs","validation_loss")]))
  data.frame(subset=c("Primary","Repeat"),tab,
             common_terms=sum(m & r),union_terms=sum(m | r),
             common_validation_draws=length(intersect(v$dss$validation_ids,v$secondary$validation_ids)))
}

chicago_scores <- function(z,model) {
  year <- as.integer(format(z$dates,"%Y"))
  err <- z$m-z$obs
  totals <- rowSums(z$obs)
  cover <- z$lo<=z$obs & z$obs<=z$hi
  monthly <- data.frame(model=model,month=z$dates,
    RMSE=sqrt(rowMeans(err^2)),MAE=rowMeans(abs(err)),NLPD=-rowMeans(z$lp),
    coverage95=rowMeans(cover),width95=rowMeans(z$hi-z$lo),
    observed=totals,predicted=rowSums(z$m),lower=z$tq[1,],upper=z$tq[2,])
  annual <- do.call(rbind,lapply(2014:2015,function(y) {
    i <- which(year==y)
    e <- err[i,]
    means <- colMeans(e)
    within <- sweep(e,2L,means,"-")
    stopifnot(abs(mean(e^2)-mean(means^2)-mean(within^2))<1e-9)
    data.frame(model=model,year=y,cells=length(e),RMSE=sqrt(mean(e^2)),MAE=mean(abs(e)),
        NLPD=-mean(z$lp[i,]),coverage95=mean(cover[i,]),width95=mean(z$hi[i,]-z$lo[i,]),
        group_mean_RMSE=sqrt(mean(means^2)),within_group_RMSE=sqrt(mean(within^2)),
        predicted=sum(z$m[i,]),observed=sum(totals[i]),
        total_months_covered=sum(totals[i]>=z$tq[1,i] & totals[i]<=z$tq[2,i]),
        clipped_low=z$clips[as.character(y),1],clipped_high=z$clips[as.character(y),2])
  }))
  j <- which(year==2015L)
  n <- length(z$means)
  chains <- do.call(rbind,lapply(seq_len(n),function(i) {
    e <- z$means[[i]][j,]-z$obs[j,]
    omit <- (n*z$m[j,]-z$means[[i]][j,])/(n-1)-z$obs[j,]
    data.frame(model=model,chain=i,RMSE=sqrt(mean(e^2)),MAE=mean(abs(e)),
               omit_RMSE=sqrt(mean(omit^2)),omit_MAE=mean(abs(omit)))
  }))
  cells <- data.frame(model=model,month=rep(z$dates,ncol(err)),group=rep(seq_len(ncol(err)),each=nrow(err)),
    observed=c(z$obs),predicted=c(z$m),log_mass=c(z$lp),lower=c(z$lo),upper=c(z$hi))
  list(scores=annual,monthly=monthly,chains=chains,cells=cells)
}

chicago_contrasts <- function(monthly,seed) {
  annual <- monthly[format(monthly$month,"%Y")=="2015",]
  x <- split(annual,annual$model)
  set.seed(seed)
  # Average 4 circular blocks of 3 successive months. Resample months jointly
  # over methods and groups. For RMSE undo monthly roots before aggregating.
  starts <- matrix(sample.int(12,40000L,replace=TRUE),nrow=10000L)
  indices <- do.call(cbind,lapply(0:2,function(h) (starts-1L+h)%%12L+1L))
  leave <- t(vapply(1:12,function(i) (1:12)[-i],integer(11)))
  out <- lapply(intersect(c("Adaptive GLS","GLSS"),names(x)),function(name) {
    stopifnot(identical(x[[name]]$month,x$GLS$month),nrow(x$GLS)==12L)
    do.call(rbind,lapply(c("RMSE","MAE","NLPD"),function(metric) {
      a <- x[[name]][[metric]]
      b <- x$GLS[[metric]]
      score <- function(v,index) {
        mat <- matrix(v[index],nrow=nrow(index))
        if (metric=="RMSE") sqrt(rowMeans(mat^2)) else rowMeans(mat)
      }
      diff <- function(i) score(a,i)-score(b,i)
      loo <- diff(leave)
      limits <- quantile(diff(indices),c(.025,.975),names=FALSE)
      data.frame(comparison=paste(name,"minus GLS"),metric=metric,
                 delta=diff(matrix(1:12,1)),months_won=sum(a<b),months_tied=sum(a==b),
                 loo_min=min(loo),loo_max=max(loo),block_lower=limits[1],block_upper=limits[2])
    }))
  })
  do.call(rbind,out)
}

chicago_report <- function(data,root,settings,app,study) {
  if (!rmarkdown::pandoc_available()) stop("Install Pandoc to render the Chicago report.")
  v <- chicago_read("gls",data,root,settings,app,study)
  a <- chicago_read("adaptive_gls",data,root,settings,app,study)
  stopifnot(identical(v$forecasts$GLS$obs,a$forecasts[[1]]$obs))
  labels <- c("GLS","Adaptive GLS",if (!is.null(v$dss)) "GLSS")
  f <- c(v$forecasts,a$forecasts)[labels]
  checks <- c(v$identity,a$identity)[labels]
  bind <- function(z,k) do.call(rbind,lapply(z,"[[",k))
  by_model <- lapply(labels,function(label) chicago_scores(f[[label]],label))
  tables <- list(settings=settings)
  for (k in names(by_model[[1]])) tables[[k]] <- bind(by_model,k)
  for (k in names(checks[[1]])) tables[[k]] <- bind(checks,k)
  tables$paired <- chicago_contrasts(tables$monthly,settings$seed)
  for (k in c("diagnostics","discount","draws")) tables[[k]] <-
    rbind(data.frame(model="GLS",v[[k]]),data.frame(model="Adaptive GLS",a[[k]]))
  tables$influence <- chicago_influence(tables$identity_cells)
  if (is.null(v$dss)) {
    for (x in list(v$screen,a$screen))
      stopifnot(is.data.frame(x), nrow(x)==6416L, !anyDuplicated(x[c("source","target","lag")]),
                all(is.finite(x$exceedance_probability)),all(x$selected==(x$exceedance_probability > x$c_A)))
    tables$screen <- rbind(data.frame(model="GLS",v$screen),data.frame(model="Adaptive GLS",a$screen))
  } else {
    tables$dss <- v$dss$path
    tables$dss_repeat <- v$secondary$path
    tables$stability <- chicago_stability(v)
    tables$terms <- v$dss$terms
    tables$validation <- data.frame(month=data$dates[49:60],v$dss$loss)
    colnames(tables$validation)[-1] <- paste0("candidate_",tables$dss$candidate)
  }
  stopifnot(nrow(tables$cells)==length(labels)*24L*552L,!anyDuplicated(tables$cells[c("model","month","group")]),
            all(tables$scores$cells==6624),all(tables$scores$observed==rep(c(5385,5359),length(labels))),
            is.null(v$dss) || all(abs(colMeans(v$dss$loss)-tables$dss$validation_loss)<1e-12))
  report <- file.path(root,"reports")
  dir.create(report,recursive=TRUE,showWarnings=FALSE)
  for (name in names(tables)) store_csv(tables[[name]],file.path(report,paste0(name,".csv")))
  template <- if (is.null(tables$screen)) file.path(study,"Chicago.Rmd") else
    file.path(dirname(dirname(study)), "amplitude.Rmd")
  rmarkdown::render(template,output_file="Chicago.html",output_dir=report,
    intermediates_dir=tempdir(),params=list(path=report),quiet=TRUE,
    envir=new.env(parent=globalenv()))
  print(subset(tables$scores,year==2015),row.names=FALSE)
  message("Verified results. Open ",file.path(report,"Chicago.html"))
}
