# Read published classifications and traces. Reuse archived diagnostics.
root <- normalizePath(commandArgs(TRUE)[1])
cmp <- read.csv(file.path(root,"results/comparison.csv"))
chains <- read.csv(file.path(root,"results/chain-partitions.csv"))
stopifnot(nrow(cmp)==10L,nrow(chains)==40L)
for(i in 1:nrow(cmp)){
    r <- cmp[i,]
    folder <- file.path(root,"results",r$version,if(r$model=="Exp-W")"graph" else "mode")
    if (r$version %in% c("v0","v4")) folder <- file.path(root,"results",paste0(r$version,"-",basename(folder),"-"))
    get_file <- function(f) if(r$version %in% c("v0","v4")) paste0(folder,f) else file.path(folder,f)
    site <- read.csv(get_file("sites.csv"))
    reps <- read.csv(get_file("representatives.csv"))
    tr <- read.csv(gzfile(get_file("traces.csv.gz")))
    checks <- read.csv(get_file("diagnostics.csv"))
    p <- as.matrix(read.csv(get_file("co-membership.csv"),header=FALSE))
    keep <- tr[tr$iteration>2000,]
    stopifnot(nrow(keep)==8000L,all(tr$chain==rep(1:4,each=4000)),all(tr$iteration==rep(1:4000,4)),
              nrow(site)==100,all(dim(p)==c(100,100)),all(diag(p)==1),all(p==t(p)),
              r$groups==length(unique(site$pooled_Dahl)),abs(reps$ARI[2]-r$ARI)<1e-10,
              r$exact_draws==sum(keep$exact),r$accepted==sum(keep$label_moves),
              r$proposed==sum(keep$label_proposals),r$path_accepted==sum(keep$paths_accepted),
              r$path_attempts==sum(keep$occupied),nrow(checks)==r$monitored,
              abs(checks$rhat[checks$variable=="loglik"]-r$rhat_loglik)<1e-10)
    if(r$version %in% c("v3","v4")) stopifnot(all(p==outer(site$group,site$group,"==")),all(keep$occupied==5))
    if (r$version=="v0") {
        moves <- read.csv(file.path(root,"results/five-version-movement.csv"))
        a <- moves[moves$version=="V0" & moves$model==r$model & moves$phase=="retained",]
        stopifnot(nrow(a)==1,all(keep$label_proposals<=100),a$proposed==r$proposed,
                  a$self+a$proposed==800000,a$accepted==r$accepted,a$rejected+a$accepted==a$proposed)
        ref <- read.csv(gzfile(file.path(root,"results/v1",if (r$model=="Exp-W") "graph" else "mode","traces.csv.gz")))
        stopifnot(all(tr$ARI[tr$iteration==2000] < ref$ARI[ref$iteration==2000]))
    }
    for(ch in 1:4){
        one <- chains[chains$model==r$model & chains$version==r$version & chains$chain==ch,]
        stopifnot(nrow(one)==1L,abs(one$ARI-reps$ARI[ch+2L])<1e-10,
                  one$occupied==length(unique(site[[paste0("Dahl_chain_",ch)]])))
    }
}
cat("Checked ten fits, 40 chain partitions and 160,000 stored sweep records.\n")

perf <- read.csv(file.path(root,"results/v4-order-performance.csv"))
grp <- read.csv(file.path(root,"results/v4-group-chains.csv"))
for (m in unique(cmp$model)) {
    for (phase in c("warmup","retained")) {
        a <- perf[perf$model==m & perf$phase==phase,]
        tot <- function(col,i) sum(a[[col]][a$kind %in% i])
        stopifnot(nrow(a)==5,tot("attempts",c("empty","nonempty"))==8000,
                  tot("attempts",c("relocate","swap"))==tot("attempts","nonempty"),
                  tot("accepted",c("relocate","swap"))==tot("accepted","all"))
    }
    g <- grp[grp$version=="V4" & grp$model==m,]
    id <- if(m=="Exp-W") "graph" else "mode"
    z <- read.csv(file.path(root,"results",paste0("v4-",id,"-sites.csv")))
    stopifnot(nrow(g)==20,all(g$fraction==1),all(g$order_switches==0))
    for (ch in 1:4) {
        v <- g[g$chain==ch,]
        stopifnot(all(z[[paste0("Dahl_chain_",ch)]]==v$dominant_order[match(z$group,v$group)]))
    }
}
cat("Verified order assignments and separate move counts for both gates.\n")
