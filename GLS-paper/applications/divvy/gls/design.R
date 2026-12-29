divvy_plan <- function(profile) {
  budget <- switch(profile,smoke=c(4,24,12,24,6),short=c(4,400,200,240,40),
             pilot=c(4,15000,5000,240,40),
             diagnostic=c(4,3000,1500,800,100),publication=c(10,50000,25000,4500,100),
             stop("Choose smoke, short, pilot, diagnostic or publication"))
  cfg <- as.data.frame(as.list(setNames(as.integer(budget),
       c("chains","iterations","warmup","pred","checkpoint"))))
  model <- rep(c("dynamic-graph","adaptive"),3)
  window <- rep(c("annual","aug","aug"),each=2)
  horizon <- c(3L,3L,3L,3L,24L,24L)
  data.frame(model=model,window=window,horizon=horizon,
     job=c("annual-gls","annual-adaptive","3h-gls","3h-adaptive","24h-gls","24h-adaptive"),
     seed=c(20265220L,20267220L,20293220L,20295220L,20313220L,20315220L),
     profile=profile,cfg,row.names=NULL)
}

# The clock is a grid of local slot labels. Weekend counts are legitimate predictors.
divvy_panel <- function(root=datadir) {
  zip <- file.path(root,"divvy-24-od-202511-202610-workdays.zip")
  getcsv <- function(name,...) read.csv(unz(zip,name),...)
  e <- getcsv("edges.csv")
  id <- e$Edge
  A <- as.matrix(getcsv("A.csv",header=FALSE))
  dimnames(A) <- list(id,id)
  stopifnot(identical(id,sprintf("e%02d",1:24)),sum(A)==82L,
            all(A==outer(e$a,e$b,"==")),all(diag(A)==0),all(rowSums(A)>0))
  cal <- getcsv("calendar-history.csv")
  pre <- read.csv(file.path(root,"october-lag-history.csv"))
  cols <- c("timestamp",id)
  d <- rbind(pre[cols],cal[cols])
  expected <- paste(rep(seq(as.Date("2025-10-25"),as.Date("2026-10-31"),by="day"),each=8),
                    sprintf("%02d:00:00",seq(0,21,3)))
  wd <- d$timestamp>="2025-11" & as.integer(format(as.Date(d$timestamp),"%u"))<=5L
  y <- as.matrix(d[id])
  check <- getcsv("counts.csv")
  stopifnot(identical(expected,d$timestamp),all(is.finite(y)),all(y>=0),all(y==round(y)),
            sum(wd)==2080L,sum(y[wd,])==770335L,identical(d$timestamp[wd],check$timestamp),
            all(y[wd,]==as.matrix(check[id])),all(wd[-seq_len(nrow(pre))]==cal$is_workday))
  list(edges=e,A=A,y=y,clock=d$timestamp,weekday=wd)
}

divvy_data <- function(p,window,horizon,model) {
  annual <- window=="annual"
  if (annual) stopifnot(horizon==3L)
  stopifnot(window %in% c("annual","aug"),horizon %in% c(3L,24L),
            model %in% c("dynamic-graph","adaptive"))
  month <- substr(p$clock,1,7)
  train_start <- if(annual) "2025-11" else "2026-06"
  last_month <- if(annual) "2026-10" else "2026-08"
  target <- which(p$weekday & month>=train_start & month<=last_month)
  origin <- target-horizon%/%3L
  times <- p$clock[target]
  te <- if(annual) integer() else which(month[target]==last_month)
  tr <- if(annual) seq_along(target) else which(target<=min(origin[te]))
  stopifnot(!any(tr %in% te),length(tr)>0)
  cut <- findInterval(origin[te],target)
  if(!annual) stopifnot(all(cut<te),all(cut>=max(tr)),all(diff(cut)>=0),
                        all(target[cut]<=origin[te]),all(target[cut+1L]>origin[te]))
  if(window=="aug") stopifnot(length(tr)==360L,length(te)==168L)
  Y <- p$y[target,]
  # Predictor offsets are measured from the target, including the direct 24h shift.
  lags <- c(1L,2L,3L,4L,8L,56L)+as.integer(horizon%/%3L-1L)
  stopifnot(all(target-max(lags)>0L),all(target-min(lags)<=origin))
  std <- function(x) scale(x,center=colMeans(x[tr,,drop=FALSE]),
                           scale=pmax(apply(x[tr,,drop=FALSE],2,sd),1e-8))
  x <- lapply(lags,function(h) log1p(p$y[target-h,,drop=FALSE]))
  X <- do.call(cbind,lapply(x,std))
  Q <- model.matrix(~factor(substr(times,12,13))+factor(format(as.Date(times),"%u")))[,-1,drop=FALSE]
  if (annual) {
    phase <- 2*pi*as.numeric(as.Date(times)-as.Date("2025-11-01"))/365
    Q <- cbind(Q,annual_sine=sin(phase),annual_cosine=cos(phase))
  }
  list(Y=Y,X=X,Q=Q,times=times,train=tr,test=te,cut=cut,origin=p$clock[origin[te]],
       last_known=times[cut],lags=lags,A=p$A,graph=bdynets::gls_graph(data.frame(name=colnames(Y)),p$A))
}

divvy_spec <- function(p,job) {
  m <- job$model
  d <- divvy_data(p,job$window,job$horizon,m)
  ctrl <- bdynets::gls_control("quick",backend="cpp", selection=bdynets:::.gls_launcher_selection(), nb_size_prior=bdynets:::.gls_launcher_prior(), dss_weight="fisher",seed=job$seed,n_iter=job$iterations,
     burn_mcmc=job$warmup,n_chains=job$chains,parallel_chains=TRUE,thin=1L,
     baseline_pooling=if(m=="adaptive") "adaptive" else "independent",
     discount_grid=c(.90,.95,.98,.995),discount_prior=rep(.25,4L),
     discount_update="collapsed",hybrid_sampler=TRUE,global_scale_interweave=TRUE,
     factor_shift=TRUE,affinity_model="graph_laplace",
     predictive_draws=job$pred,progress_every=0L)
  a <- bdynets::gls_all_pairs(d$graph,ctrl,lags=d$lags)
  a <- a[a$target==a$source | d$A[cbind(a$target,a$source)]==1,]
  a$predictor <- as.integer(a$source+(match(a$lag,d$lags)-1L)*24L)
  a$pair_id <- seq_len(nrow(a))
  a$affinity <- 1
  aff <- bdynets:::.gls_study_make_graph_laplace_feature(d$graph,a,ctrl$graph_laplace_rho0)
  stopifnot(nrow(a)==636L,!anyDuplicated(a[c("target","predictor")]),max(a$predictor)<=ncol(d$X))
  list(d=d,pairs=a,aff=aff,ctrl=ctrl,static=FALSE)
}

divvy_fit <- function(s,job,cp,cores,version) {
  tr <- s$d$train
  Y <- s$d$Y[tr,,drop=FALSE]
  X <- s$d$X[tr,,drop=FALSE]
  Q <- s$d$Q[tr,,drop=FALSE]
  means <- pmax(colMeans(Y),0.5/length(tr))
  cp <- bdynets:::.gls_checkpoint_directory(cp,job$checkpoint)
  lock <- bdynets:::.gls_checkpoint_lock(file.path(cp,"run.lock"))
  on.exit(filelock::unlock(lock))
  store <- bdynets:::.gls_checkpoint_store(cp,NULL,job$checkpoint,job$checkpoint,
    file.exists(file.path(cp,"run.rds")),list(Y=Y,X=X,covariates=Q,pairs=s$pairs,
    control=s$ctrl,aff=s$aff,version=version,method=job$model))
  ids <- seq_len(job$chains)
  workers <- min(cores,job$chains)
  step <- function(id) bdynets:::fit_general_chain(Y,X,Q,s$pairs,means,id,0,
                                      s$ctrl,store,s$aff)
  if(workers==1L) {
    chains <- lapply(ids,step)
  } else if(.Platform$OS.type=="windows") {
    chains <- bdynets:::fit_general_chains_psock(ids,workers,Y,X,Q,s$pairs,means,
                                                0,s$ctrl,store,s$aff)
  } else {
    chains <- parallel::mclapply(ids,step,mc.cores=workers,mc.preschedule=FALSE,mc.set.seed=FALSE)
  }
  bdynets:::.gls_check_chains(chains,ids)
  stopifnot(identical(vapply(chains,function(x)x$chain_id,integer(1)),ids))
  structure(list(chains=chains,draw_store=store,pairs=s$pairs,control=s$ctrl),
            class=c("gls_general_fit","list"))
}
