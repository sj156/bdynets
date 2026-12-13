#!/usr/bin/env Rscript
# Both horizons share a single user-supplied CPU budget.
args <- commandArgs(TRUE)
if (any(!grepl("^--[a-z-]+=.+$", args))) stop("Use --option=value.")
keys <- sub("^--([^=]+)=.*$", "\\1", args)
if (anyDuplicated(keys) || any(!keys %in% c("action","profile","cores","results-dir")))
  stop("Repeated or unknown option.")
opts <- setNames(sub("^--[^=]+=", "", args),keys)
get_option <- function(key,default) if (key %in% keys) opts[[key]] else default
action <- match.arg(get_option("action","plan"),c("plan","run","report","data"))
profile <- match.arg(get_option("profile","full"),c("full","smoke"))
parent <- path.expand(get_option("results-dir","/Volumes/MCMC/GLS"))
if (!grepl("^(/|[A-Za-z]:/)",parent)) stop("--results-dir must be absolute.")
entry <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
tools_dir <- dirname(normalizePath(gsub("~+~"," ",entry,fixed=TRUE)))
invoke <- function(script,options) {
  status <- system2(file.path(R.home("bin"),"Rscript"),
                    shQuote(c(file.path(tools_dir,script),options)))
  if (status!=0L) stop(script," failed: ",paste(options,collapse=" "))
  TRUE
}
tasks <- data.frame(group=rep(c("gls","competitors"),2),
                    horizon=rep(c("one-step","24h"),each=2))
common <- c(paste0("--profile=",profile),paste0("--results-dir=",parent))
launch <- function(i,action,cores=NULL) {
  invoke(sprintf("divvy-%s.R",tasks$group[i]),
         c(common,paste0("--action=",action),paste0("--horizon=",tasks$horizon[i]),
           if (!is.null(cores)) paste0("--cores=",cores)))
}
if (action %in% c("plan","run")) {
  input <- get_option("cores","")
  budget <- suppressWarnings(as.integer(input))
  if (!grepl("^[1-9][0-9]*$",input) || is.na(budget)) stop("Specify a positive --cores=N.")
  competitors <- if (profile=="full") 38L else 30L
  capacity <- c(20L,competitors,10L,competitors)
  # Allocate complete ten-chain fits before assigning spare cores to competitors.
  if (budget < 10L) stop("The joint Divvy launcher needs --cores=10 or greater.")
  minimum <- c(10L,1L,10L,1L)
  waves <- list()
  for (j in seq_len(nrow(tasks))) {
    last <- length(waves)
    if (!last || sum(minimum[waves[[last]]])+minimum[j]>budget) waves[[last+1L]] <- j
    else waves[[last]] <- c(waves[[last]],j)
  }
  cat(sprintf("Total CPU budget %d. Each GLS fit runs ten concurrent chains.\n",budget))
  for (i in waves) {
    allocation <- minimum[i]
    while(sum(allocation)<budget && any(allocation<capacity[i])) {
      eligible <- which(allocation<capacity[i])
      j <- eligible[which.min(allocation[eligible]/capacity[i][eligible])]
      allocation[j] <- allocation[j]+1L
    }
    for (j in seq_along(i)) launch(i[j],"plan",allocation[j])
    if (action=="run") {
      child <- function(j) launch(i[j],"run",allocation[j])
      if (.Platform$OS.type=="unix" && length(i)>1L) {
        results <- parallel::mclapply(seq_along(i),child,mc.cores=length(i),mc.preschedule=FALSE)
        if (!all(vapply(results,identical,logical(1),TRUE))) stop("A Divvy launcher failed; inspect its output.")
      } else for (j in seq_along(i)) child(j)
    }
  }
}
if (action=="data") {
  launch(1,"data")
  root <- file.path(tools_dir,"../applications/divvy/workstation")
  source(file.path(root,"24h/data.R"),local=TRUE)
  cat("Verified 24-hour calendar origins for all August targets.\n")
}
if (action=="report") for (i in seq_len(nrow(tasks))) launch(i,"report")
if (action %in% c("report","run")) {
  invoke("divvy-paired-errors.R",paste0("--results-dir=",parent))
  comparisons <- list()
  for (horizon in c("one-step","24h")) {
    folder <- if (horizon=="one-step") "divvy-summer" else "divvy-summer-24h"
    report <- file.path(parent,folder,"reports","august-comparison-with-adaptive.csv")
    scores <- read.csv(report)
    stopifnot(nrow(scores)==36L,length(unique(scores$model))==9L,
              sum(scores$block==0)==9L,all(scores$cells[scores$block==0]==4032L))
    comparisons[[horizon]] <- data.frame(horizon=horizon,scores)
    cat("Verified forecast comparison:",report,"\n")
  }
  combined <- file.path(parent,"divvy-summer","reports","both-horizons-comparison.csv")
  write.csv(do.call(rbind,comparisons),combined,row.names=FALSE)
  cat("Both horizons:",combined,"\n")
}
