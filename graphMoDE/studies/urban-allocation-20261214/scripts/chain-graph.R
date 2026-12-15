# Explicit run entry point; sourcing the core modules never starts a fit.
args <- commandArgs(TRUE)
stopifnot(length(args)==4L)
root <- normalizePath(args[1]); ch <- as.integer(args[2])
study <- normalizePath(args[3]); dll <- normalizePath(args[4])
reg <- jsonlite::read_json(file.path(root,"registration.json"),simplifyVector=TRUE)
stopifnot(ch %in% seq_len(reg$chains),reg$sweeps==4000,reg$config$warmup==2000)
source(file.path(study,"scripts/load-core.R"))
v4 <- identical(reg$version,"v4")
joint <- v4 || identical(reg$version,"v3")
mass <- if (v4) reg$order_mass else NULL
stopifnot(if(v4) identical(mass,0.5) else is.null(reg$order_mass))
stopifnot(reg$model=="graph",reg$version %in% c("v0","v2","v3","v4"),
          reg$proposal==switch(reg$version,v0="original",v2="candidate_fixed",v3="joint_path",v4="joint_path_order"))
for(f in names(reg$runtime_sha256))
    stopifnot(identical(digest::digest(file=file.path(study,"../../..",f),algo="sha256"),reg$runtime_sha256[[f]]))
load_urban_core(study,dll,joint)
v0 <- identical(reg$version,"v0")
design <- if(v0) .gmde_urban_contexts else .gmde_urban_candidate_contexts
folder <- file.path(root,paste0("chain-",ch))
stopifnot(dir.create(folder))
write_rds <- function(obj,name) {
    path <- file.path(folder,name)
    saveRDS(obj,paste0(path,".part"),compress=FALSE)
    stopifnot(file.rename(paste0(path,".part"),path))
}
load_table <- function(name) read.csv(file.path(study,"../urban-lagged-20261213/data",name))
counts <- load_table("Y.csv")
roads <- load_table("roads.csv")
pre <- load_table("prehistory.csv")
ids <- counts$site_id
Y <- as.matrix(counts[-1])
hist_y <- matrix(NA_integer_,length(ids),24)
hist_y[cbind(match(pre$site_id,ids),pre$t+24L)] <- pre$count
distance <- matrix(0,length(ids),length(ids))
edges <- cbind(match(roads$from,ids),match(roads$to,ids))
distance[edges] <- distance[cbind(edges[,2],edges[,1])] <- roads$length_km
stopifnot(identical(ids,1:100),identical(names(counts)[-1],sprintf("t%03d",1:168)),
          !anyNA(hist_y), sum(distance>0)==344, sum(roads$bridge)==2)
input <- list(ids=ids,Y=Y,history=hist_y,edge_lengths=distance,adjacency=1*(distance>0))
cfg <- reg$config
cfg$initial_h <- reg$initial_h[ch]
cfg$initial_log_range_offset <- reg$initial_log_range_offsets[ch]
cfg$u0 <- .gmde_urban_range_center(input,cfg)
Z0 <- .gmde_first_count_start(Y[,1],ids,cfg$K)
stopifnot(all(tabulate(Z0,cfg$K)==10L))
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(reg$start_seeds[ch])
initial_design <- design(input,Z0,cfg)
stopifnot(reg$proposal %in% c("original","candidate_fixed","joint_path","joint_path_order"),cfg$first_lag==1L,cfg$rho==5,
          identical(cfg$discount_bounds,c(.8,.999)),identical(reg$initial_discount_bounds,c(.9,.999)))
# Match the original initialization interval. Sampling uses cfg from sweep one.
init_cfg <- cfg
if (!is.null(reg$initial_discount_bounds)) {
    bounds <- reg$initial_discount_bounds
    stopifnot(length(bounds)==2L, all(is.finite(bounds)), bounds[1] < bounds[2],
              bounds[1] >= cfg$discount_bounds[1], bounds[2] <= cfg$discount_bounds[2])
    init_cfg$discount_bounds <- bounds
}
state <- .gmde_urban_initialize(input,init_cfg,Z0,initial_design)
graph <- .gmde_expw_road_hmc_kernel(input,cfg,.GlobalEnv)
lag_one <- TRUE
write_rds(list(state=state,Z0=Z0,cfg=cfg),"initial.rds")
set.seed(reg$sweep_seeds[ch])
finished <- 0L
started <- Sys.time()
all_y <- cbind(hist_y,Y)
# The first-sweep helper takes a two-argument HMC callback. Supply the actual
# chain iteration here so the existing adaptation advances and freezes on time.
advance_graph <- function(s,unused) graph$step(s,it)
tryCatch({
    for (first in seq.int(1L,reg$sweeps,by=50L)) {
        block <- seq.int(first,first+49L)
        labels <- matrix(NA_integer_,length(block),length(ids))
        traces <- vector("list",length(block))
        allocation <- vector("list",length(block))
        if(v4) order_moves <- vector("list",length(block))
        draws <- if (first>cfg$warmup) vector("list",length(block)) else NULL
        for (j in seq_along(block)) {
            it <- block[j]
            contexts <- design(input,state$Z,cfg)
            # Check all lag indices directly from the incoming membership.
            # Empty classes use zero for all non-intercept components.
            for (k in seq_len(cfg$K)) {
                rows <- which(state$Z==k)
                mean_curve <- if (length(rows)) log1p(colMeans(all_y[rows,,drop=FALSE])) else numeric(ncol(all_y))
                for (jlag in seq_len(k)) {
                    lag <- if (lag_one) jlag else jlag-1L
                    stopifnot(identical(as.numeric(contexts[[k]]$F[,jlag+1L]),
                                        as.numeric(mean_curve[24L+seq_len(ncol(Y))-lag])))
                }
            }
            if (v0) {
                # Section 3.3 retains the incoming design throughout the scan.
                result <- .gmde_urban_sweep(input,state,contexts,advance_graph)
                result$contexts <- contexts
                mv <- result$moves
                nonself <- mv$proposal != mv$before
                stopifnot(nrow(mv)==100L,all(mv$proposal %in% 1:10),
                    all(is.na(mv$log_ratio[!nonself])),all(is.finite(mv$log_ratio[nonself])),
                    !any(mv$moved & !nonself),!any(mv$log_ratio[nonself]>=0 & !mv$moved[nonself]),
                    all(result$state$Z==ifelse(mv$moved,mv$proposal,mv$before)))
            } else {
                result <- .gmde_urban_candidate_sweep(input,state,contexts,"graph",advance_graph,joint=joint,order_mass=mass)
                if(v4) order_moves[[j]] <- result$order_move
                stopifnot(all(result$moves$proposal!=result$moves$before),
                    max(abs(result$moves$log_target_delta+result$moves$log_q_reverse-result$moves$log_q_forward-result$moves$log_ratio))<1e-7,
                    !any(result$moves$log_target_delta>1e-8 & !result$moves$moved))
            }
            state <- result$state
            allocation[[j]] <- result$moves
            if (it==cfg$warmup) graph$freeze()
            suff <- .gmde_sufficient(Y,state$Z,cfg$K)
            stopifnot(all(suff$N==state$N), all(suff$S==state$S), all(state$d>cfg$discount_bounds[1] & state$d<cfg$discount_bounds[2]))
            eta <- .gmde_urban_eta(state$theta,result$contexts)
            em <- .gmde_poisson_emission_cpp(Y,eta)
            labels[j,] <- state$Z
            traces[[j]] <- c(iteration=it,occupied=sum(state$N>0),loglik=sum(em[cbind(seq_along(ids),state$Z)]),
                log_kappa=state$u,log_h=log(state$h),field_rms=sqrt(mean(state$field^2)),
                field_loglik=.gmde_softmax_loglik_cpp(state$field,state$Z),
                label_moves=sum(result$moves$moved),label_proposals=sum(result$moves$proposal!=result$moves$before),
                paths_accepted=sum(result$path_accepted,na.rm=TRUE),discounts_accepted=sum(result$discount_accepted,na.rm=TRUE),
                graph_accept=as.integer(result$graph_accepted),multiplier=unname(result$graph_diagnostic["multiplier"]),
                divergent=unname(result$graph_diagnostic["divergent"]),
                setNames(state$d,paste0("d",seq_len(cfg$K))),setNames(state$N,paste0("N",seq_len(cfg$K))))
            if (first>cfg$warmup) draws[[j]] <- list(theta=state$theta,field=state$field)
            finished <- it
            if (it<=3L || it%%25L==0L) {
                cat(it,"sweeps;",round(as.numeric(difftime(Sys.time(),started,units="secs")),1),
                    "seconds;",sum(state$N>0),"occupied\n")
                flush.console()
            }
        }
        record <- list(iterations=block,labels=labels,trace=do.call(rbind,traces),draws=draws,allocation=allocation)
        if(v4) record$order_moves <- order_moves
        write_rds(record,sprintf("block-%04d.rds",finished))
        write_rds(list(finished=finished,state=state,graph=graph,rng=.Random.seed),
                  "checkpoint.rds")
    }
    write_rds(list(completed=finished,chain=ch,seconds=as.numeric(difftime(Sys.time(),started,units="secs"))),"done.rds")
},error=function(e) {
    write_rds(list(completed=finished,message=conditionMessage(e),state=state,rng=.Random.seed,
                   block=block,labels=labels,traces=traces,draws=draws,allocation=allocation,
                   order_moves=if(v4 && exists("order_moves",inherits=FALSE)) order_moves else NULL),"failure.rds")
    stop(e)
})
