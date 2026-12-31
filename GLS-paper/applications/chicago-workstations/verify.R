#!/usr/bin/env Rscript
# Read-only, fit-free validation of the release and optional smoke records.
root <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])))
source(file.path(root,"launch.R"))
source(file.path(root,"stream.R"))
stopifnot(read.dcf(file.path(root,"bdynets","DESCRIPTION"))[1L,"Version"]=="0.3.0.9023")
hosts <- c("mac-mini","linux")
for(prof in c("smoke","full")){
  plan <- do.call(rbind,lapply(hosts,function(h)study_plan(root,prof,host=h)))
  stopifnot(!anyDuplicated(plan$job),!anyDuplicated(plan$signature),all(plan$profile==prof),
    all(plan$panel==study_panels(prof)),nrow(plan)==if(prof=="full")22L else 16L,
    all(table(plan$method[plan$method%in%study_neural])==if(prof=="full")3L else 1L))
  b <- subset(plan,method%in%study_bayes)
  stopifnot(nrow(b)==2,length(unique(b$seed))==1L,all(b$checkpoint<=100L),
            all(b$retained*b$thin==b$iterations-b$warmup),
            all(b$forecasts%%b$chains==0L),all(b$forecasts<=b$chains*b$retained))
  ids <- study_forecast_ids(b[1L,])
  stopifnot(identical(ids,study_forecast_ids(b[2L,])))
  if(prof=="full") {
    stopifnot(all(b$chains==8L),all(b$iterations==23000L),all(b$warmup==3000L),
              all(b$thin==1L),all(b$retained==20000L),all(b$forecasts==16000L),
              all(b$checkpoint==100L),identical(ids,seq.int(5L,159995L,10L)),
              identical(tabulate((ids-1L)%/%20000L+1L,8L),rep(2000L,8L)))
  } else stopifnot(all(b$chains==4L),all(b$warmup*2L==b$iterations),all(b$thin==2L))
  cat(prof,nrow(plan),"distinct jobs,",b$sites[1],"sites,",b$valid[1],"forecast cells\n")
}
get_data <- function(id)readRDS(file.path(root,"data",paste0(id,".rds")))
lar <- get_data("large")
for(id in c("smoke","reference")){
 d <- get_data(id)
 ii <- seq_len(ncol(d$Y))
 stopifnot(identical(d$Y,lar$Y[,ii]),identical(d$Q,lar$Q),identical(d$time,lar$time),
           all(d$graph$A==lar$graph$A[ii,ii]),all(d$mask==lar$mask[,ii]))
}
cat("Verified common dates, nested panels and induced graph edges.\n")
opt <- commandArgs(TRUE)
if(length(opt)){
  if(length(opt)!=2)stop("Supply both smoke output roots positionally, mac-mini first, then linux.")
  d <- get_data("smoke")
  controls <- list()
  for(i in seq_along(hosts)) {
    p <- study_plan(root,"smoke",host=hosts[i])
    for(j in seq_len(nrow(p))){
      a <- p[j,]
      z <- read_result(a,file.path(path.expand(opt[i]),"smoke",a$job))
      stopifnot(identical(z$mask,d$mask),identical(z$observed,d$Y[d$te,]),
                all(is.finite(z$result$mu)),z$row$n==sum(d$mask))
      if(a$method%in%study_bayes) {
        pred <- z$result$prediction
        meta <- z$result$metadata
        stopifnot(identical(pred$draws,seq_len(32)),identical(pred$rows,d$te),
           identical(pred$mean,z$result$mu),meta$control$n_chains==4,
           meta$control$projected_scale==log(2)/qnorm(.975),
           meta$control$graph_ar==0,meta$control$level_ar==0,
           meta$control$work_prior=="adaptive",meta$control$likelihood=="poisson",
           nrow(meta$detail$terms)==2*nrow(d$pairs))
        r <- pred$rate_moments
        u <- exp(r$location+r$variance/2)
        stopifnot(max(abs(apply(u,1:2,mean)/pred$mean-1))<1e-8,
                  max(abs(apply(u,1:2,max)/apply(u,1:2,sum)-r$max_share))<1e-8)
        controls[[a$method]] <- meta$control
      }
    }
  }
  stopifnot(controls$gls$matched=="GLS",controls$re$matched=="RE-GLS")
  controls$gls$matched <- "RE-GLS"
  stopifnot(identical(controls$gls,controls$re))
  cat("Verified 16 smoke results, controls, IDs and integrated means. Smoke checks are functional only.\n")
}
