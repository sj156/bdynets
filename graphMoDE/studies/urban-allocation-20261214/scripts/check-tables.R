# Read published classifications and traces. Reuse archived diagnostics.
root <- normalizePath(commandArgs(TRUE)[1])
cmp <- read.csv(file.path(root,"results/comparison.csv"))
chains <- read.csv(file.path(root,"results/chain-partitions.csv"))
stopifnot(nrow(cmp)==6L,nrow(chains)==24L)
for(i in 1:nrow(cmp)){
    r <- cmp[i,]
    folder <- file.path(root,"results",r$version,if(r$model=="Exp-W")"graph" else "mode")
    site <- read.csv(file.path(folder,"sites.csv"))
    reps <- read.csv(file.path(folder,"representatives.csv"))
    tr <- read.csv(gzfile(file.path(folder,"traces.csv.gz")))
    checks <- read.csv(file.path(folder,"diagnostics.csv"))
    p <- as.matrix(read.csv(file.path(folder,"co-membership.csv"),header=FALSE))
    keep <- tr[tr$iteration>2000,]
    stopifnot(nrow(keep)==8000L,all(tr$chain==rep(1:4,each=4000)),all(tr$iteration==rep(1:4000,4)),
              nrow(site)==100,all(dim(p)==c(100,100)),all(diag(p)==1),all(p==t(p)),
              r$groups==length(unique(site$pooled_Dahl)),abs(reps$ARI[2]-r$ARI)<1e-10,
              r$exact_draws==sum(keep$exact),r$accepted==sum(keep$label_moves),
              r$proposed==sum(keep$label_proposals),r$path_accepted==sum(keep$paths_accepted),
              r$path_attempts==sum(keep$occupied),nrow(checks)==r$monitored,
              abs(checks$rhat[checks$variable=="loglik"]-r$rhat_loglik)<1e-10)
    if(r$version=="v3") stopifnot(all(p==outer(site$group,site$group,"==")),all(keep$occupied==5))
    for(ch in 1:4){
        one <- chains[chains$model==r$model & chains$version==r$version & chains$chain==ch,]
        stopifnot(nrow(one)==1L,abs(one$ARI-reps$ARI[ch+2L])<1e-10,
                  one$occupied==length(unique(site[[paste0("Dahl_chain_",ch)]])))
    }
}
cat("Checked six fits, 24 chain partitions and 96,000 stored sweep records.\n")
