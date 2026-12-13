# Check the arithmetic of the published tables. No fitting or chain diagnostics.
args <- commandArgs(TRUE)
stopifnot(length(args)==1L)
study <- normalizePath(args[1])
r <- file.path(study,"results")
truth <- read.csv(file.path(study,"truth/groups.csv"))
fits <- read.csv(file.path(r,"comparison.csv"))
chains <- read.csv(file.path(r,"chains.csv"))
stopifnot(identical(truth$site_id,1:100),all(table(truth$group)==20L))
for (arm in c("graph","mode")) {
    model <- if (arm=="graph") "Exp-W" else "MoDE"
    fit <- fits[fits$model==model,]
    rows <- chains[chains$model==model,]
    z <- read.csv(file.path(r,arm,"sites.csv"))
    reps <- read.csv(file.path(r,arm,"representatives.csv"))
    stopifnot(nrow(fit)==1L,identical(rows$chain,1:4),identical(z$site_id,truth$site_id),
              identical(z$group,truth$group),identical(z$group_name,truth$group_name))
    for (name in reps$partition) {
        ref <- reps[reps$partition==name,]
        counts <- table(factor(truth$group,1:5),factor(z[[name]],1:10))
        both <- sum(choose(counts,2))
        split <- sum(choose(rowSums(counts),2))-both
        mixed <- sum(choose(colSums(counts),2))-both
        match <- as.integer(clue::solve_LSAP(counts,maximum=TRUE))
        matched <- sum(counts[cbind(1:5,match)])
        ari <- mclust::adjustedRandIndex(truth$group,z[[name]])
        stopifnot(abs(ref$ARI-ari)<1e-12,ref$split_pairs==split,ref$merged_pairs==mixed,
                  ref$matched_sites==matched,ref$occupied==sum(colSums(counts)>0))
        if (name=="pooled_Dahl") {
            sizes <- apply(counts,1,function(x) paste(sort(x[x>0],decreasing=TRUE),collapse="+"))
            stopifnot(abs(fit$ARI-ari)<1e-12,fit$occupied==ref$occupied,fit$chain==ref$chain,
                      fit$iteration==ref$iteration,fit$matched_sites==matched,fit$split_pairs==split,
                      fit$merged_pairs==mixed,all(sizes==as.character(unlist(fit[1,9:13]))))
        } else if (name!="initial") {
            row <- rows[rows$chain==ref$chain,]
            stopifnot(nrow(row)==1,abs(row$ARI-ari)<1e-12,row$K==ref$occupied,
                      row$split==split,row$mixed==mixed)
        }
    }
    tr <- read.csv(file.path(r,arm,"traces.csv.gz"))
    stopifnot(nrow(tr)==16000L,all(table(tr$iteration)==4),!anyDuplicated(tr[c("iteration","chain")]))
    kept <- tr[tr$iteration>2000,]
    sizes <- as.matrix(kept[paste0("N",1:10)])
    discounts <- as.matrix(kept[paste0("d",1:10)])
    stopifnot(nrow(kept)==8000L,all(rowSums(sizes)==100),all(rowSums(sizes>0)==kept$occupied),
              all(discounts>.8 & discounts<.999),sum(sizes>=11)==40000,
              abs(mean(discounts[sizes>=11]<.805)-fit$near_lower)<1e-12,
              sum(kept$label_moves)==fit$accepted,sum(kept$label_proposals)==fit$proposed,
              sum(kept$occupied==5)==fit$K5_draws,sum(rows$office_together)==fit$office_together,
              abs(sum(kept$paths_accepted)/sum(kept$occupied)-fit$path_rate)<1e-12)
    msg <- sprintf("%s  ARI %.6f  groups %d  split %d  mixed %d  matched %d  near boundary %d/40000",
                   model,fit$ARI,fit$occupied,fit$split_pairs,fit$merged_pairs,
                   fit$matched_sites,sum(discounts[sizes>=11]<.805))
    cat(msg,"\n")
}
