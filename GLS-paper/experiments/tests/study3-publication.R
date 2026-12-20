#!/usr/bin/env Rscript
# Use only the frozen inputs. All mock scores and partial job records are in
# an isolated temporary directory. This test never runs a sampler.
script <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE))
paper <- dirname(dirname(dirname(normalizePath(gsub("~+~"," ",script,fixed=TRUE)))))
for (f in c("archive.R","analysis.R","diagnostics.R","finish.R"))
  source(file.path(paper,"experiments","03-surges","publication",f))
rejects <- function(expr) inherits(try(expr,silent=TRUE),"try-error")
args <- commandArgs(TRUE)
if (length(args)!=1L) stop("Supply the path to the original inputs directory.")
source_bundle <- normalizePath(args[1],mustWork=TRUE)
bundle <- tempfile("study3-fixture-")
dir.create(file.path(bundle,"study3"),recursive=TRUE)
stopifnot(file.copy(file.path(source_bundle,"specification.txt"),bundle),
          all(file.copy(file.path(source_bundle,"study3",c("panels","study3-comparison.dcf")),
                        file.path(bundle,"study3"),recursive=TRUE)))
a <- s3_open(paper,bundle)
stopifnot(nrow(a$jobs)==400L,all(s3_scan(a)$jobs$status=="new"),a$compatible)
dir.create(a$root,recursive=TRUE)
input <- readRDS(file.path(bundle,"study3","panels","03-surges","config.rds"))
config <- list(case=input$case,profile=input$profile,seed=input$seed,generator_id=input$generator_id,
               runtime=a$runtime,data_config_id=s3_hash(input))
saveRDS(config,file.path(a$root,"config.rds"))
a <- s3_open(paper,bundle)
fake <- function(i, status="complete") {
  row <- a$jobs[i, ]
  id <- s3_identity(a,row)
  j <- lapply(row[c("case","scenario","replicate","profile","seed","panel_md5","method","method_seed")],unname)
  j$identity <- id$details
  j$fit_id <- id$id
  j$execution_controls <- id$details$controls
  j$status <- status
  dir.create(row$dir,recursive=TRUE,showWarnings=FALSE)
  if (status == "complete") {
    tx <- endsWith(row$scenario,"transmit-on")
    gain <- if (tx) row$replicate/10 else row$replicate/20
    j$scores <- data.frame(case=row$case,scenario=row$scenario,replicate=row$replicate,method=row$method,
      window=s3_windows,metric="mae",cells=unlist(row[s3_windows]),
      value=c(15,11,9) - (row$method=="gls")*gain)
    j$record_id <- s3_hash(j)
    if (i != 1L) write.csv(data.frame(ParameterType="network_RMS",
      SplitRhat=if(i==2L) 1.02 else 1,ESS=600),file.path(row$dir,"diagnostics.csv"),row.names=FALSE)
  }
  saveRDS(j,file.path(row$dir,"job.rds"))
}

joint <- which(a$jobs$scenario=="local-on-transmit-on")
pending <- joint[a$jobs$method[joint]=="gls"]
for (i in setdiff(seq_len(400),c(pending,tail(setdiff(joint,pending),25)))) fake(i)
for (i in head(pending,25)) {
  fake(i,"running")
  chk <- file.path(a$jobs$dir[i],"checkpoint")
  dir.create(file.path(chk,"gls-test"),recursive=TRUE)
  saveRDS(list(store=list(path=file.path(chk,"gls-test"))),file.path(chk,"run.rds"))
}
scan <- s3_scan(a)
s3_inventory(a,scan)
jobs <- scan$jobs
stopifnot(sum(jobs$status=="complete")==325L,sum(jobs$status=="resume")==25L,
          sum(jobs$status=="new")==50L,rejects(s3_report(a,scan)),
          rejects(s3_batch(jobs,56,41,40)))
b <- s3_batch(jobs,56,100,40)
stopifnot(nrow(b)==14L,all(b$method=="gls"),all(b$replicate==1:14),
          nrow(s3_batch(jobs,56,45,40))==2L,
          all(c("--model=adaptive","--resume=true","--method=gls",
                "--scenario=local-on-transmit-on") %in% s3_command(a,b)))
for (i in which(jobs$status!="complete")) fake(i)
complete <- s3_scan(a)
stopifnot(all(complete$jobs$status=="complete"), nrow(s3_batch(complete$jobs,4,1,40))==0)
s3_report(a,complete)
dest <- list.dirs(a$out,recursive=FALSE)
z <- read.csv(file.path(dest,"study3-adjusted.csv"))
d <- read.csv(file.path(dest,"diagnostics-by-fit.csv"))
stopifnot(length(dest)==1L, file.exists(paste0(dest,".tar.gz")), nrow(z)==6L,
          all(z$n==50), all(abs(z$adjusted_gain-mean((1:50)/20))<1e-10),
          all(abs(z$se-sd((1:50)/20)/sqrt(50))<1e-10),
          sum(d$status=="missing")==1,sum(d$status=="flag")==1)
wrong <- complete$scores
wrong$cells[1] <- 1L
stopifnot(rejects(study3_tables(wrong,a$out)),
          rejects(study3_tables(rbind(wrong[-1,],wrong[2,]),a$out)))
file <- file.path(a$jobs$dir[1],"job.rds")
j <- readRDS(file)
j$scores$value[1] <- 6
saveRDS(j,file)
stopifnot(s3_scan(a,a$jobs[1,])$jobs$status=="invalid")
message("Synthetic archive checks passed. No fitted results were generated.")
