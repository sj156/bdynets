# Validate a frozen cohort before averaging. Never let a later partial
# run silently change the denominator in the December paper.
grid_means <- function(x,reference,model_id) {
  key <- c("study","case","specification","decision","replicate","seed")
  metrics <- c("count_MAE","count_RMSE","mean_neg_log_prob","coverage95","width95")
  stopifnot(all(x$model %in% c("vanilla","adaptive")), model_id %in% x$model)
  x <- x[x$model==model_id,]
  expected <- ifelse(x$decision=="continuous","gls","glss")
  if(model_id=="adaptive") expected <- paste0("adaptive_",expected)
  stopifnot(identical(x$method,expected),all(x$coverage95>=0 & x$coverage95<=1))
  stopifnot(nrow(x)==540L,nrow(reference)==540L,!anyDuplicated(x[key]),
            !anyDuplicated(reference[key]),all(is.finite(as.matrix(x[metrics]))))
  z <- merge(x,reference,by=key,suffixes=c("",".old"))
  stopifnot(nrow(z)==540)
  if(model_id=="vanilla") for(k in metrics)
    stopifnot(max(abs(z[[k]]-z[[paste0(k,".old")]]))<1e-10)
  z$coverage95 <- 100*z$coverage95
  agg <- aggregate(z[metrics],z[c("study","decision")],mean)
  tag <- paste(ifelse(agg$study=="paired","Paired","Signal"),
               ifelse(agg$decision=="continuous","Continuous","DSS (1 SE)"),model_id)
  stopifnot(!anyDuplicated(tag))
  v <- t(apply(agg[metrics],1,function(w) sprintf("%.*f",c(3,3,3,2,3),w)))
  rownames(v) <- tag
  v
}
surge_means <- function(scores) {
  metrics <- c("mae","intensity_rmse","deviance","log_score","coverage95","width95")
  x <- subset(scores,window=="all" & metric %in% metrics)
  stopifnot(all(x$case=="03-surges"),all(x$cells==6000),all(is.finite(x$value)),
            !anyDuplicated(x[c("scenario","replicate","method","metric")]))
  ids <- c("gls","gls-dss","gls-tolerance","gls-own","gls-own-dss","gls-own-tolerance")
  scenarios <- c("local-off-transmit-off","local-off-transmit-on","local-on-transmit-off")
  # Freeze the three complete factorial cells even if the fourth later finishes.
  stopifnot(all(x$scenario %in% c(scenarios,"local-on-transmit-on")))
  x <- x[x$scenario %in% scenarios,]
  stopifnot(nrow(x)==5400,all(x$replicate %in% 1:50),all(x$method %in% ids),
            length(unique(x$panel_md5))==150,!anyNA(x$panel_md5),
            nrow(unique(x[c("scenario","replicate","panel_md5")]))==150)
  x$value[x$metric=="coverage95"] <- x$value[x$metric=="coverage95"]*100
  pooled <- t(sapply(ids,function(m) {
    u <- subset(x,method==m)
    v <- tapply(u$value,u$metric,mean)[metrics]
    sprintf("%.*f",c(3,3,3,3,2,3),v)
  }))
  pairs <- t(sapply(scenarios,function(id) {
    a <- subset(x,scenario==id & metric=="mae")
    matched <- merge(subset(a,method=="gls"),subset(a,method=="gls-own"),
                     by=c("replicate","panel_md5"))
    stopifnot(nrow(matched)==50)
    d <- matched$value.x-matched$value.y
    c("50",sprintf("%+.3f",mean(d)),sprintf("%.3f",sd(d)/sqrt(50)))
  }))
  list(pooled=pooled,pairs=pairs)
}
read_jobs <- function(dir,panels) {
  stopifnot(nrow(panels)==200,!anyDuplicated(panels[c("scenario","replicate")]))
  cfg <- readRDS(file.path(dir,"config.rds"))
  stopifnot(identical(cfg$runtime$baseline_pooling,"adaptive"))
  sha <- function(v) digest::digest(v,algo="sha256")
  runtime <- sha(cfg$runtime)
  schedule <- list(n_chains=4L,n_iter=15000L,burn_mcmc=5000L,thin=1L)
  paths <- Sys.glob(file.path(dir,"local-*","rep-*","gls*","job.rds"))
  if(!length(paths)) stop("No surge jobs in ",dir)
  do.call(rbind,lapply(paths,function(path) {
    job <- readRDS(path)
    if(!identical(job$status,"complete")) return(NULL)
    id <- job$identity
    panel <- panels[panels$scenario==job$scenario & panels$replicate==job$replicate,]
    stopifnot(nrow(panel)==1,identical(job$panel_md5,panel$panel_md5),
              identical(job$case,"03-surges"),identical(job$profile,"full"),
              identical(id$runtime,runtime),identical(id$method,job$method),
              identical(id$profile,job$profile),identical(id$chain_schedule,schedule),
              identical(job$method_seed,panel$seed+311L*match(job$method,c("gls-own","gls"))),
              identical(id$seed,job$method_seed),
              identical(id$controls,job$execution_controls),
              is.data.frame(job$scores),nrow(job$scores)>0,
              all(c("case","scenario","replicate","method","window","metric","value","cells") %in% names(job$scores)))
    stopifnot(job$profile=="full",job$method %in% c("gls","gls-own"),
              identical(job$fit_id,sha(job$identity)),
              identical(job$record_id,sha(job[setdiff(names(job),"record_id")])),
              all(job$scores$scenario==job$scenario),all(job$scores$replicate==job$replicate),
              all(job$scores$method %in% paste0(job$method,c("","-dss","-tolerance"))))
    data.frame(job$scores,panel_md5=job$panel_md5)
  }))
}
