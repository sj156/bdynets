# Export readable data from the bundled, unchanged PNAR objects; no model fitting.
script_arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
stopifnot(length(script_arg)==1L,requireNamespace("jsonlite",quietly=TRUE))
root <- normalizePath(file.path(dirname(sub("^--file=","",script_arg)),".."),winslash="/",mustWork=TRUE)
e <- new.env();load(file.path(root,"data/crime.rda"),e);load(file.path(root,"data/crime_W.rda"),e)
Y <- as.matrix(e$crime);W <- as.matrix(e$crime_W)
stopifnot(identical(dim(Y),c(72L,552L)),identical(dim(W),c(552L,552L)),
  all(is.finite(Y)),all(Y>=0),all(Y==floor(Y)),all(is.finite(W)),all(W>=0),all(diag(W)==0))
A <- (W>0|t(W)>0)*1;diag(A) <- 0
names_full <- sprintf("area_%03d",seq_len(ncol(Y)))
dimnames(Y) <- list(NULL,names_full);dimnames(A) <- dimnames(W) <- list(names_full,names_full)
dates <- seq(as.Date("2010-01-01"),by="month",length.out=72)
period <- c(rep("history",12),rep("train",36),rep("validation",12),rep("test_exploratory",12))
write <- function(x,path)write.csv(x,file.path(root,path),row.names=FALSE)
write(data.frame(date=dates,period=period,Y,check.names=FALSE),"data/counts_monthly.csv")
write(data.frame(region=names_full,W,check.names=FALSE),"data/weights_row_normalized.csv")
write(data.frame(region=names_full,A,check.names=FALSE),"data/adjacency_binary.csv")
edge <- which(upper.tri(A)&A>0,arr.ind=TRUE)
write(data.frame(region_i=names_full[edge[,1]],region_j=names_full[edge[,2]],
  index_i=edge[,1],index_j=edge[,2]),"data/edges_undirected.csv")
dir.create(file.path(root,"data/panel144"),showWarnings=FALSE)
args <- commandArgs(TRUE);source_arg <- grep("^--panel144-source=",args,value=TRUE)
if(length(source_arg)) {
  source <- readRDS(sub("^--panel144-source=","",source_arg))
  ids144 <- source$original_indices
} else ids144 <- read.csv(file.path(root,"data/panel144/selected_regions.csv"))$original_index
stopifnot(length(ids144)==144L,!anyDuplicated(ids144),all(ids144 %in% 1:552))
write(data.frame(region=names_full[ids144],original_index=ids144),"data/panel144/selected_regions.csv")
write(data.frame(date=dates,period=period,Y[,ids144],check.names=FALSE),"data/panel144/counts_monthly.csv")
write(data.frame(region=names_full[ids144],A[ids144,ids144],check.names=FALSE),"data/panel144/adjacency_binary.csv")
saveRDS(list(original_indices=ids144),file.path(root,"data/panel144/indices.rds"))
