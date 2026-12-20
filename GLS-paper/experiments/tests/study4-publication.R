#!/usr/bin/env Rscript
# Synthetic artifact and sign checks. No MCMC, network or existing output required.
file <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
here <- file.path(dirname(dirname(normalizePath(gsub("~+~"," ",file,fixed=TRUE)))),"04-sign-reversal")
for (part in c("options","io")) source(file.path(here,paste0("driver-",part,".R")))
for (name in c("design","inventory","analysis","diagnostics","report"))
  source(file.path(here,"publication",paste0(name,".R")))
root <- tempfile("study4-test-")
dir.create(root)
Sys.setenv(BDYNETS_FLAT_STUDY_ROOT=root)
rows <- s4p_roster(root)
stopifnot(nrow(rows)==250L,sum(rows$required)==100L,all(s4p_roster(root,"full")$required))
rows <- subset(rows,required)
ctx <- list(config=list(here=here,profile="full",runtime=list(test=TRUE)),streams=s4p_streams(),
            reference=file.path(here,"reference","pilot-001"),mixed_scorer="test",out=root)
expect_error <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
synthetic <- function(row) {
  stopifnot(s4p_inputs(row,ctx,create=TRUE))
  case <- dirname(row$dir)
  truth <- readRDS(file.path(case,"truth.rds"))
  p <- expand.grid(target=1:30,source=1:30)
  p$true_pre <- p$estimated_pre <- as.vector(truth$A_pre)
  p$true_post <- p$estimated_post <- as.vector(truth$A_post)
  if (row$design=="mixed") {
    base <- readRDS(file.path(dirname(rows$dir[rows$design=="common" & rows$replicate==row$replicate]),"data.rds"))
    mixed <- readRDS(file.path(case,"data.rds"))
    stable <- s4p_steady(ctx$streams[[row$replicate*5L]])
    stopifnot(identical(base$Y[1:150,],mixed$Y[1:150,]),identical(base$Y[,-stable],mixed$Y[,-stable]),
              sum(stable%%2L)==7L,all(truth$A_post[stable,]==truth$A_pre[stable,]))
    # One steady link has a spurious sign reversal. GLSS drops it.
    i <- which(p$target==stable[1L] & p$source==1L)
    p$estimated_post[i] <- -p$true_pre[i]
  }
  selected <- p$true_pre!=0
  if (row$design=="mixed") selected[i] <- FALSE
  a <- rbind(data.frame(p,decision="continuous",selected=TRUE),
             data.frame(p,decision="paired_1se",selected=selected))
  scores <- data.frame(method="gls-adaptive",decision=c("continuous","paired_1se"),
    test_MAE=c(1,1+row$replicate/100),test_RMSE=2,mean_neg_log_prob=2,coverage90=.9,width90=4)
  s4_stage(s4p_config(ctx,row),case,"adaptive-gls",function() {
    saveRDS(list(),file.path(row$dir,"fit.rds"))
    saveRDS(list(),file.path(row$dir,"scored.rds"))
    for (f in basename(s4p_artifacts)[3:8]) {
      x <- switch(f,"pairs.csv"=a,"scores.csv"=scores,
        "diagnostics.csv"=data.frame(ParameterType=c("tau","network_RMS"),SplitRhat=c(1,1.1),ESS=700),
        "chain-signs.csv"=data.frame(chain=rep(1:4,2),decision=rep(c("continuous","pooled_paired_1se"),each=4),
                                     cross_total=58,cross_both_signs=57),
        "support-agreement.csv"=data.frame(chain1=c(1,1,1,2,2,3),chain2=c(2,3,4,3,4,4),jaccard=.9),
        data.frame(dummy=1))
      write.csv(x,file.path(row$dir,f),row.names=FALSE)
    }
    s4p_artifacts
  })
}
stopifnot(s4p_scan(ctx,rows[1L,])$status=="no-data")
for (k in seq_len(nrow(rows))) synthetic(rows[k,])
jobs <- s4p_scan(ctx,rows)
stopifnot(all(jobs$status=="complete"))
incomplete <- jobs
incomplete$status[1L] <- "retry"
expect_error(s4p_report(ctx,incomplete))
s4p_report(ctx,jobs)
folder <- list.dirs(root,recursive=FALSE,full.names=TRUE)
folder <- folder[startsWith(basename(folder),"study4-results-")]
stopifnot(length(folder)==1L,file.exists(paste0(folder,".tar.gz")))
z <- read.csv(file.path(folder,"study4-by-replicate.csv"))
delta <- read.csv(file.path(folder,"study4-contrasts.csv"))
d <- subset(delta,metric=="mae" & contrast=="GLSS minus GLS")
stopifnot(nrow(z)==200L,all(z$reverse_correct==1),all(z$excluded==(z$method=="GLSS")),
          all(abs(subset(z,design=="mixed" & method=="GLS")$false_reversal-1/28)<1e-10),
          all(subset(z,design=="mixed" & method=="GLSS")$false_reversal==0),
          all(abs(subset(z,design=="mixed")$steady_correct-27/28)<1e-10),
          all(abs(d$mean-.255)<1e-10),all(abs(d$se-sd((1:50)/100)/sqrt(50))<1e-10),
          all(read.csv(file.path(folder,"diagnostics-by-fit.csv"))$status=="flag"))
expect_error(s4p_tables(z[-1L,],root))
expect_error(s4p_tables(rbind(z,z[1L,]),root))
row <- rows[1L,]
cat("changed",file=file.path(row$dir,"pairs.csv"),append=TRUE)
stopifnot(s4p_scan(ctx,row)$status=="invalid")
job <- readRDS(file.path(row$dir,"job.rds"))
job$status <- "running"
saveRDS(job,file.path(row$dir,"job.rds"))
dir.create(file.path(row$dir,"draws"))
saveRDS(list(path=file.path(row$dir,"draws")),file.path(row$dir,"draw_store.rds"))
stopifnot(s4p_scan(ctx,row)$status=="rescore")
stopifnot(file.rename(file.path(row$dir,"fit.rds"),file.path(row$dir,"chain_1.rds")))
stopifnot(s4p_scan(ctx,row)$status=="resume")
job$identity$seed <- 0L
saveRDS(job,file.path(row$dir,"job.rds"))
stopifnot(s4p_scan(ctx,row)$status=="invalid")
message("Study 4 synthetic checks passed. No MCMC fits were run.")
