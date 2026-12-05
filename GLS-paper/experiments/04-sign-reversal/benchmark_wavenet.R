#!/usr/bin/env Rscript
# Rscript benchmark_wavenet.R CASE_DIRECTORY [full|smoke] [seed]
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
here <- dirname(normalizePath(gsub("~+~"," ",script,fixed=TRUE)))
source(file.path(here,"driver-options.R"))
args <- commandArgs(TRUE)
if(!length(args) %in% 1:3) stop("Supply case directory, optional profile and seed.")
case <- normalizePath(args[1L],mustWork=TRUE)
profile <- if(length(args)>=2L) match.arg(args[2L],c("full","smoke")) else "full"
rep <- as.integer(sub("^rep-","",basename(s4_rep_parent(case))))
seed <- if(length(args)==3L) as.integer(args[3L]) else 247000L+rep
stopifnot(is.finite(seed),seed>0L)
for(name in c("neural-models.R","neural-training.R","neural-runtime.R"))
  source(file.path(dirname(here),"01-graph-error",name))
runtime <- study1_torch_runtime()
panel <- readRDS(file.path(case,s4_data_name()))
stopifnot(identical(dim(panel$Y),c(450L,30L)),identical(panel$split$train,1:300),
  identical(panel$split$test,376:450))
out <- file.path(s4_methods(case),"graph-wavenet")
dir.create(file.path(out,"input"),recursive=TRUE,showWarnings=FALSE)
write_matrix <- function(value,path) write.table(unname(value),path,sep=",",row.names=FALSE,col.names=FALSE)
write_matrix(panel$Y,file.path(out,"input","Y.csv"))
write_matrix(panel$graph$A,file.path(out,"input","A.csv"))
prediction <- study1_neural_forecast("graph-wavenet",panel,profile,seed,out)
mu <- prediction$mean;obs <- panel$Y[panel$split$test,,drop=FALSE]
write_matrix(mu,file.path(out,"test-mean.csv"))
metrics <- data.frame(method="graph-wavenet",mae=mean(abs(obs-mu)),
  deviance=mean(bdynets::poisson_deviance(obs,mu)),test_cells=length(mu),
  panel_sha256=digest::digest(file=file.path(case,s4_data_name()),algo="sha256"))
write.csv(metrics,file.path(out,"metrics.csv"),row.names=FALSE)
saveRDS(list(implementation="R torch",runtime=runtime,seed=seed,split=panel$split,
  panel_sha256=metrics$panel_sha256,point_forecast_only=TRUE),file.path(out,"fit.rds"))
print(metrics)
