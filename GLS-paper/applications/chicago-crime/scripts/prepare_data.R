# Export readable data from the bundled, unchanged PNAR objects; no model fitting.
script_arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
stopifnot(length(script_arg)==1L,requireNamespace("jsonlite",quietly=TRUE))
root <- normalizePath(file.path(dirname(sub("^--file=","",script_arg)),".."),winslash="/",mustWork=TRUE)
e <- new.env();load(file.path(root,"data/full/crime.rda"),e);load(file.path(root,"data/full/crime_W.rda"),e)
Y <- as.matrix(e$crime);W <- as.matrix(e$crime_W)
stopifnot(identical(dim(Y),c(72L,552L)),identical(dim(W),c(552L,552L)),
  all(is.finite(Y)),all(Y>=0),all(Y==floor(Y)),all(is.finite(W)),all(W>=0),all(diag(W)==0))
A <- (W>0|t(W)>0)*1;diag(A) <- 0
names_full <- sprintf("area_%03d",seq_len(ncol(Y)))
dimnames(Y) <- list(NULL,names_full);dimnames(A) <- dimnames(W) <- list(names_full,names_full)
dates <- seq(as.Date("2010-01-01"),by="month",length.out=72)
period <- c(rep("history",12),rep("train",36),rep("validation",12),rep("test_exploratory",12))
write <- function(x,path)write.csv(x,file.path(root,path),row.names=FALSE)
write(data.frame(date=dates,period=period,Y,check.names=FALSE),"data/full/counts_monthly.csv")
write(data.frame(region=names_full,W,check.names=FALSE),"data/full/weights_row_normalized.csv")
write(data.frame(region=names_full,A,check.names=FALSE),"data/full/adjacency_binary.csv")
edge <- which(upper.tri(A)&A>0,arr.ind=TRUE)
write(data.frame(region_i=names_full[edge[,1]],region_j=names_full[edge[,2]],
  index_i=edge[,1],index_j=edge[,2]),"data/full/edges_undirected.csv")
input <- readRDS(file.path(root,"data/pilot12/input.rds"))
ids <- input$original_indices
stopifnot(identical(unname(input$Y),unname(Y[13:72,ids])),
  identical(unname(input$pre_history),unname(Y[1:12,ids])),
  identical(unname(input$graph$A),unname(A[ids,ids])))
write(data.frame(date=dates,period=period,Y[,ids],check.names=FALSE),"data/pilot12/counts_monthly.csv")
write(data.frame(date=dates[1:12],input$pre_history,check.names=FALSE),"data/pilot12/history_2010.csv")
write(data.frame(date=dates[13:72],period=period[13:72],input$Y,check.names=FALSE),"data/pilot12/responses_2011_2015.csv")
write(data.frame(date=dates[13:72],input$covariates,check.names=FALSE),"data/pilot12/covariates.csv")
write(data.frame(region=names_full[ids],original_index=ids,
  full_degree=rowSums(A)[ids],within_pilot_degree=rowSums(input$graph$A)),"data/pilot12/selected_regions.csv")
write(data.frame(region=names_full[ids],input$graph$A,check.names=FALSE),"data/pilot12/adjacency_binary.csv")
write(data.frame(region=names_full[ids],input$graph$W,check.names=FALSE),"data/pilot12/weights_row_normalized.csv")
write(input$pairs,"data/pilot12/candidate_pairs_base.csv")
fit <- readRDS(file.path(root,"pilot/discount050_099/fit.rds"))
write(fit$pairs,"data/pilot12/candidate_pairs_multilag.csv")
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
jsonlite::write_json(list(history_dates=as.character(dates[1:12]),response_dates=as.character(dates[13:72]),
  response_rows=list(train=1:36,validation=37:48,test=49:60),lags=c(1L,3L,12L),
  region_indices=ids,selection="BFS from original index 1; sorted neighbor indices; graph only",
  test_status="2015 is exploratory and has already been viewed",
  covariates="For full-panel month m (Jan2010=1): trend=(m-30)/18; sin(2*pi*m/12); cos(2*pi*m/12).",
  original_input_md5=unname(tools::md5sum(file.path(root,"data/pilot12/input.rds")))),
  file.path(root,"data/pilot12/split_and_lags.json"),auto_unbox=TRUE,pretty=TRUE)
jsonlite::write_json(list(lags=c(1L,3L,12L),chi_update_steps=5L,
  discount_grid=seq(.5,.99,length.out=10),discount_prior=rep(.1,10),chains=4L,
  iterations=12000L,warmup=4000L,thin=1L,retained_draws=32000L,
  fit="pilot/discount050_099/fit.rds",plan="pilot/discount050_099/plan.json",
  status="chi convergence insufficient; predictive tail instability observed; exploratory pilot"),
  file.path(root,"pilot/current_configuration.json"),auto_unbox=TRUE,pretty=TRUE,digits=16)
cat("Full 72x552; pilot 72x12 with 12-month history; reference 72x144: verified and exported.\n")
