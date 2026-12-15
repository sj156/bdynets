# Extract pooled and within-chain representatives from a fresh four-chain fit.
# Does not start a chain, change the run directory or use labels to choose a draw.
args <- commandArgs(TRUE)
stopifnot(length(args)==3L)
study <- normalizePath(args[1])
root <- normalizePath(args[2])
out <- args[3]
stopifnot(!file.exists(out))
source(file.path(study,"../../../bdynets/R/gmde-partition.R"))
reg <- jsonlite::read_json(file.path(root,"registration.json"),simplifyVector=TRUE)
stopifnot(reg$chains==4,reg$sweeps==4000,reg$config$warmup==2000,
          reg$proposal %in% c("original","candidate_fixed","joint_path","joint_path_order"),reg$config$first_lag==1,reg$config$rho==5,
          identical(reg$config$discount_bounds,c(.8,.999)))
ids <- as.character(read.csv(file.path(study,"../urban-lagged-20261213/data/Y.csv"))$site_id)
blocks <- lapply(1:4,function(ch) {
    folder <- file.path(root,paste0("chain-",ch))
    done <- readRDS(file.path(folder,"done.rds"))
    stopifnot(done$completed==4000,done$chain==ch)
    do.call(rbind,lapply(seq(2050L,4000L,by=50L),function(last) {
        b <- readRDS(file.path(folder,sprintf("block-%04d.rds",last)))
        stopifnot(identical(b$iterations,seq.int(last-49L,last)),
                  identical(dim(b$labels),c(50L,100L)),all(b$labels %in% 1:10))
        b$labels
    }))
})
pick <- function(chains) {
    labels <- do.call(rbind,blocks[chains])
    fit <- structure(list(draws=list(Z=labels),unit_ids=ids,
                          retained_iterations=rep(2001:4000,length(chains))),class="gmde_fit")
    d <- gmde_partition(fit)
    list(Z=d$partition,chain=chains[1L+(d$draw_index-1L)%/%2000L],iteration=d$iteration)
}
reps <- c(list(pooled_Dahl=pick(1:4)),setNames(lapply(1:4,pick),paste0("Dahl_chain_",1:4)))
sites <- read.csv(file.path(study,"../urban-lagged-20261213/truth/groups.csv"))
stopifnot(identical(as.character(sites$site_id),ids))
summary_rows <- list()
for (nm in names(reps)) {
    d <- reps[[nm]]
    sites[[nm]] <- unname(d$Z)
    summary_rows[[nm]] <- data.frame(partition=nm,occupied=length(unique(d$Z)),
       ARI=mclust::adjustedRandIndex(sites$group,d$Z),iteration=d$iteration,chain=d$chain)
}
stopifnot(dir.create(out,recursive=TRUE))
write.csv(sites,file.path(out,"sites.csv"),row.names=FALSE)
write.csv(do.call(rbind,summary_rows),file.path(out,"representatives.csv"),row.names=FALSE)
