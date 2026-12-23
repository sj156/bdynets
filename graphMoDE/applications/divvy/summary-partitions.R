# Run from this directory with Rscript --vanilla summary-partitions.R.
# Reads saved pilot draws only. Chain zero is an equal-weight chain summary.
source("partition.R")
root <- Sys.getenv("DIVVY_OUTPUT","results")
out <- file.path(root,"partitions")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
panel <- readRDS("input/panel.rds")
train <- panel$Y[,25:192]
storage.mode(train) <- "double"  # Match fit.R prior calculation exactly.
test <- panel$Y[,193:360]
ids <- panel$sites$start_station_id
pair <- which(upper.tri(panel$C),arr.ind=TRUE)
i <- pair[,1]
j <- pair[,2]
edge <- panel$C[pair]==1L
focus <- which(ids[i]=="CHI00533" & ids[j]=="CHI00450" |
               ids[j]=="CHI00533" & ids[i]=="CHI00450")
stopifnot(length(focus)==1L,edge[focus],sum(edge)==309L,length(i)==4950L,
          identical(ids,rownames(train)),identical(ids,rownames(panel$C)),
          sum(train)==58429L,sum(test)==54199L)
methods <- c("graphMoDE","MoDE")
keys <- expand.grid(chain=1:4,method=methods,stringsAsFactors=FALSE)
files <- with(keys,file.path(root,paste0(method,"-",chain,".rds")))
stopifnot(all(file.exists(files)))
read_fit <- function(k) {
    fit <- readRDS(files[k])
    m <- fit$meta
    stopifnot(m$method == keys$method[k], m$chain == keys$chain[k],
              m$start == 261209900 + m$chain, m$sweep == 261211900 + m$chain,
              m$warmup == 2000L, m$sweeps == 4000L, fit$i == m$sweeps,
              identical(m$ids, ids), identical(m$m0,log(mean(train))-.005),
              identical(dim(fit$z),c(m$sweeps,100L)),all(fit$z %in% 1:10),
              length(fit$initial_z)==100L,all(fit$initial_z %in% 1:10),
              identical(as.integer(fit$state$z),unname(fit$z[m$sweeps,])))
    list(meta=m, start=fit$initial_z, z=fit$z[(m$warmup+1L):m$sweeps,])
}
fits <- lapply(seq_len(nrow(keys)),read_fit)
hash <- fits[[1]]$meta$hash
stopifnot(identical(hash,vapply(names(hash),function(path)
             digest::digest(file=path,algo="sha256"),character(1))),
          all(vapply(fits,function(x)identical(x$meta$hash,hash),logical(1))))
starts <- lapply(fits[1:4],function(x)x$start)
for (h in 1:4) stopifnot(identical(starts[[h]],fits[[h+4]]$start))
# The least-squares criterion on unordered pairs gives the same minimiser as
# the full square matrix. Collapse equivalent partitions with exact draw counts.
dahl <- function(z) {
    key <- apply(z,1L,function(row)intToUtf8(match(row,unique(row))))
    first <- which(!duplicated(key))
    weights <- tabulate(match(key,key[first]),nbins=length(first))
    A <- z[first,i,drop=FALSE]==z[first,j,drop=FALSE]
    count <- as.vector(crossprod(weights,A))
    p <- count / nrow(z)
    # Up to a shared additive constant and positive multiple, the squared
    # distance is sum(A*(N-2*count)). Resolve ties by earliest chain, then draw.
    loss <- as.vector(A %*% (nrow(z) - 2*count))
    best <- which.min(loss)
    keep <- first[best]
    same <- A[best,]
    stopifnot(all(same==(z[keep,i]==z[keep,j])),all(p>=0 & p<=1),
              sum(weights)==nrow(z),all(weights>0L),
              abs(sum((same-p)^2)-sum(p^2)-min(loss)/nrow(z))<1e-8)
    list(index=keep,z=z[keep,],same=same,p=p,distinct=length(first),
         loss=sum((same-p)^2),frequency=weights[best]/nrow(z))
}
summary_one <- function(method, chain) {
    k <- which(keys$method==method & (chain==0L | keys$chain==chain))
    z <- do.call(rbind,lapply(fits[k],function(x)x$z))
    stopifnot(nrow(z)==length(k)*2000L)
    d <- dahl(z)
    source_chain <- keys$chain[k[(d$index-1L)%/%2000L+1L]]
    iteration <- 2001L+(d$index-1L)%%2000L
    scores <- assess_partition(train,test,d$z)
    a <- vapply(starts,function(initial)ari(initial,d$z),numeric(1))
    # Local display labels are numbered by first appearance. The original
    # expert indices (also lag orders) stay separate for traceability.
    g <- match(d$z,unique(d$z))
    sizes <- tabulate(g)
    stopifnot(sum(sizes)==100L,mean(sizes[g]==1L)==scores["singleton_fraction"],
              sum(d$same)==sum(choose(sizes,2)))
    info <- data.frame(method=method,chain=chain,source_chain=source_chain,
            iteration=iteration,groups=length(sizes),singletons=sum(sizes==1L),
            sizes=paste(sizes,collapse="/"),ari_start=if(chain==0L) NA_real_ else a[chain],
            edge_fraction=mean(d$same[edge]),nonedge_fraction=mean(d$same[!edge]),
            edge_draw_fraction=mean(d$p[edge]),nonedge_draw_fraction=mean(d$p[!edge]),
            shedd_indiana_fraction=d$p[focus],shedd_indiana_same=d$same[focus],
            retained=nrow(z),distinct_partitions=d$distinct,
            representative_frequency=d$frequency,pair_sse=d$loss,as.list(scores))
    stations <- data.frame(method=method,chain=chain,station=seq_along(ids),
            id=ids,name=panel$sites$name,group=g,group_size=sizes[g],
            expert_order=d$z,train_starts=unname(rowSums(train)),test_starts=unname(rowSums(test)))
    groups <- data.frame(method=method,chain=chain,group=seq_along(sizes),
            expert_order=unique(d$z),size=sizes,
            members=vapply(seq_along(sizes),function(l)
                paste(stations$name[g==l],collapse=" | "),character(1)))
    pairwise <- data.frame(method=method,chain=chain,id1=ids[i],id2=ids[j],
            edge=edge,representative_same=d$same,draw_fraction=d$p)
    start <- data.frame(method=method,chain=chain,start_chain=1:4,ari=a)
    list(representatives=info,stations=stations,groups=groups,
         coassignment=pairwise,starts=start)
}
ans <- unlist(lapply(methods,function(method)
              lapply(0:4,function(chain)summary_one(method,chain))),recursive=FALSE)
tables <- setNames(lapply(names(ans[[1]]),function(nm)
                 do.call(rbind,lapply(ans,function(x)x[[nm]]))),names(ans[[1]]))
for (k in c(1L,6L)) {
    mean_p <- Reduce("+",lapply(ans[k+1:4],function(x)x$coassignment$draw_fraction))/4
    stopifnot(max(abs(ans[[k]]$coassignment$draw_fraction-mean_p))<1e-12)
}
rep_table <- tables$representatives
tables$agreement <- do.call(rbind,combn(seq_along(ans),2,function(k){
    data.frame(method1=rep_table$method[k[1]],chain1=rep_table$chain[k[1]],
               method2=rep_table$method[k[2]],chain2=rep_table$chain[k[2]],
               ari=ari(ans[[k[1]]]$stations$group,ans[[k[2]]]$stations$group))
},simplify=FALSE))
tables$start_pairs <- do.call(rbind,combn(1:4,2,function(k)
    data.frame(chain1=k[1],chain2=k[2],ari=ari(starts[[k[1]]],starts[[k[2]]])),simplify=FALSE))
stopifnot(nrow(tables$agreement)==45L,nrow(tables$stations)==1000L,
          nrow(tables$coassignment)==49500L,nrow(tables$representatives)==10L,
          all(tables$agreement$ari>=-1 & tables$agreement$ari<=1))
for (nm in names(tables)) {
    path <- file.path(out,paste0(nm,".csv"))
    tmp <- tempfile(tmpdir=out)
    write.csv(tables[[nm]],tmp,row.names=FALSE)
    check <- read.csv(tmp,stringsAsFactors=FALSE)
    stopifnot(isTRUE(all.equal(check,tables[[nm]],check.attributes=FALSE,tolerance=1e-11)),
              file.rename(tmp,path))
}
print(rep_table,digits=4)
print(tables$agreement,digits=4)
