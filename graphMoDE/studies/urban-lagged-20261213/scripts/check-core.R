# Deterministic source-publication checks. No random draws or MCMC runs.
args <- commandArgs(TRUE);stopifnot(length(args)==2L)
study <- normalizePath(args[1]);source(file.path(study,'scripts/load-core.R'))
load_urban_core(study,args[2])
Y <- as.matrix(read.csv(file.path(study,'data/Y.csv'))[-1])
pre <- read.csv(file.path(study,'data/prehistory.csv'));history<-matrix(0,100,24)
history[cbind(pre$site_id,pre$t+24L)]<-pre$count
cfg <- jsonlite::read_json(file.path(study,'config/graph.json'),simplifyVector=TRUE)$config
input <- list(Y=Y,history=history,ids=1:100)
Z <- .gmde_first_count_start(Y[,1],input$ids,10L)
contexts <- .gmde_urban_contexts(input,Z,cfg)
mode_cfg <- jsonlite::read_json(file.path(study,'config/mode.json'),simplifyVector=TRUE)$config
for (settings in list(cfg,mode_cfg)) {
    stopifnot(settings$first_lag==1, settings$rho==5,
              identical(settings$discount_bounds,c(.8,.999)))
}
legacy <- cfg
legacy$first_lag <- NULL
old <- .gmde_urban_contexts(input,Z,legacy)
series <- cbind(history,Y)
for (k in 1:10) {
    avg <- log1p(colMeans(series[Z==k,,drop=FALSE]))
    for (lag in seq_len(k)) {
        idx <- 24L+seq_len(168)-lag
        stopifnot(all(contexts[[k]]$F[,lag+1]==avg[idx]),
                  all(old[[k]]$F[,lag+1]==avg[idx+1L]))
    }
    stopifnot(all(contexts[[k]]$F[,1]==1))
}
empty <- .gmde_urban_contexts(input,replace(Z,Z==10,1L),cfg)[[10]]$F
stopifnot(all(empty[,1]==1),all(empty[,-1]==0))
short <- input
short$history <- history[,16:24]
stopifnot(inherits(try(.gmde_urban_contexts(short,Z,cfg),silent=TRUE),'try-error'))
state <- .gmde_sufficient(Y,Z,10L);state$Z<-Z;state$d<-rep(.95,10)
state$theta <- lapply(contexts,function(cx){p<-matrix(0,169,cx$p);p[,1]<-log(mean(Y));p})
rng_before <- if(exists('.Random.seed',.GlobalEnv)) .Random.seed else NULL
errors <- numeric()
for(k in 1:10) {
 i <- which(Z==k)[1]
 for(case in list(list(S=state$S[k,],N=state$N[k]),list(S=state$S[k,]-Y[i,],N=state$N[k]-1),list(S=state$S[k,]+Y[i,],N=state$N[k]+1),list(S=rep(0,168),N=0))) {
  guide <- .gmde_dynamic_guide(case$S,case$N,state$d[k],contexts[[k]])
  expected <- gmde_transition_log_density(state$theta[[k]],contexts[[k]]$G,guide$innovation_covariance)
  actual <- .gmde_urban_fullscore_density(case$S,case$N,state$theta[[k]],contexts[[k]]$F,state$d[k],cfg$adjustment)
  errors<-c(errors,abs(expected-actual))
 }
}
stopifnot(max(errors)<1e-6)
balance <- numeric()
for(H in list(seq(-4,5),c(1000,-1000,seq(-3,4)),rep(0,10)))for(a in 1:10)for(b in setdiff(1:10,a)) {
 A <- .gmde_urban_fullscore_lse(H[-a]);B <- .gmde_urban_fullscore_lse(H[-b])
 balance<-c(balance,abs((H[a]+H[b]-A+min(0,A-B))-(H[b]+H[a]-B+min(0,B-A))))
 if(H[b]>=H[a])stopifnot(A-B>=-1e-12)
}
stopifnot(max(balance)<1e-10)
# Follow the actual sequential allocation function with deterministic choices.
env <- new.env(parent=.GlobalEnv)
env$sample.int <- function(n,size,prob) which.max(prob)
env$runif <- function(n) rep(.5,n)
fun <- .gmde_urban_fullscore_allocation;environment(fun)<-env
ans <- fun(input,state,contexts,matrix(log(.1),100,10))
stopifnot(all(ans$moves$proposal!=ans$moves$before),
 max(abs(ans$moves$log_target_delta+ans$moves$log_q_reverse-ans$moves$log_q_forward-ans$moves$log_ratio))<1e-7,
 !any(ans$moves$log_target_delta>1e-8 & !ans$moves$moved))
suff <- .gmde_sufficient(Y,ans$state$Z,10L)
stopifnot(identical(suff$N,ans$state$N),identical(suff$S,ans$state$S),
 identical(rng_before,if(exists('.Random.seed',.GlobalEnv)) .Random.seed else NULL))
cat(jsonlite::toJSON(list(passed=TRUE,lag_cells_per_design=168*sum(1:10),empty_group=TRUE,short_history_rejected=TRUE,density_cases=length(errors),max_density_error=max(errors),balance_pairs=length(balance),max_balance_error=max(balance),sequential_sites=100,random_draws=0),auto_unbox=TRUE,pretty=TRUE),'\n')
