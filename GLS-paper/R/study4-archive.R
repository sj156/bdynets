# The published 50-replicate summaries have no individual vanilla fit records.
# An explicitly registered output archive can extend those panels with adaptive GLS.
s4_archive_entry <- function(group, entry, args) {
  if (any(startsWith(args,"--task="))) return(s4_main(group,entry,args))
  root_arg <- args[startsWith(args,"--output=")]
  root <- if(length(root_arg)==1L) sub("^--output=","",root_arg) else "~/bdynets-results/study4"
  reference <- file.path(path.expand(root),"provenance","published-gls")
  if (!dir.exists(reference)) return(s4_main(group,entry,args))

  # A direct --output pointing at a registered flat archive has the same layout
  # as --results-dir. Historical split roots keep their separate data directory.
  flat <- Sys.getenv("BDYNETS_FLAT_STUDY_ROOT",unset=NA_character_)
  if ((is.na(flat) || !nzchar(flat)) && dir.exists(file.path(root,"replicates"))) {
    Sys.setenv(BDYNETS_FLAT_STUDY_ROOT=path.expand(root))
    on.exit(if(is.na(flat)) Sys.unsetenv("BDYNETS_FLAT_STUDY_ROOT") else Sys.setenv(BDYNETS_FLAT_STUDY_ROOT=flat))
  }
  if (group == "gls" && bdynets:::.gls_launcher_selection()=="amplitude") return(s4_main(group,entry,args))
  if (any(startsWith(args,"--model="))) return(s4_main(group,entry,args))

  sys.source(file.path(dirname(dirname(entry)),"experiments","04-sign-reversal","driver-options.R"),
             envir=environment())
  config <- s4_options(group,entry,args)
  if (config$profile!="full") return(s4_main(group,entry,args))
  hashes <- c("panels.csv"="6922bd9086f069e59b01f4ba466b8723e22e346a3945f3f7f0284804d9e29294",
              "forecasts.csv"="385179ab2399a75f9d45f9ae14bc54cc9645ef33777ce057c60fd32e07cadde7",
              "structure.csv"="6a9cd226e3cb66b0daf458369b98f883d7dccf0ebb361dc7a8929e1eab7ac634")
  sha <- function(path) digest::digest(file=path,algo="sha256")
  paths <- file.path(reference,names(hashes))
  if (!all(file.exists(paths)) || !identical(unname(vapply(paths,sha,"")),unname(hashes)))
    stop("Published Study 4 reference is incomplete or changed: ",reference)
  panels <- read.csv(paths[1L])
  covered <- intersect(config$reps,unique(panels$replicate))
  if (!length(covered)) return(s4_main(group,entry,args))
  selected <- panels[panels$replicate %in% covered & panels$case %in% config$cases,]
  for(i in seq_len(nrow(selected))) {
    p <- selected[i,]
    folder <- s4_case(s4_rep(config$data_root,p$replicate),p$case)
    files <- file.path(folder,c(s4_data_name(),"truth.rds","rng-stream.rds"))
    if(!all(file.exists(files)) || !identical(unname(vapply(files,sha,"")),
       c(p$panel_sha256,p$truth_sha256,p$rng_sha256)))
      stop("Published panel, truth or RNG state differs: ",folder)
  }
  message("Reusing published vanilla GLS and GLSS summaries for ",nrow(selected),
          " registered panels. Only adaptive GLS is scheduled for these panels.")
  opts <- args[!startsWith(args,"--replicate=")]
  adaptive <- c(opts,paste0("--replicate=",paste(covered,collapse=",")),"--model=adaptive")
  reporting <- group=="report" || config$action=="report"
  if (reporting) {
    for(i in seq_len(nrow(selected))) {
      case <- s4_case(s4_rep(config$output,selected$replicate[i]),selected$case[i])
      job <- file.path(s4_records(case),"adaptive-gls","job.rds")
      if(!file.exists(job) || !identical(readRDS(job)$status,"complete"))
        stop("Waiting for adaptive GLS scores for the published comparison: ",job,call.=FALSE)
    }
  }
  scores <- s4_main(group,entry,adaptive)
  if (reporting && setequal(covered,1:50))
    s4_published_report(config,reference,scores,s4_flat())
  if (reporting && !setequal(covered,1:50))
    message("The selected adaptive scores are reported separately. Published vanilla summaries cover 50 panels per strength.")
  extra <- setdiff(config$reps,covered)
  if(length(extra)) s4_main(group,entry,c(opts,paste0("--replicate=",paste(extra,collapse=",")),"--model=both"))
  invisible(scores)
}

s4_published_report <- function(config,reference,scores,flat) {
  # The source records coverage as a percentage. Use these units for both arms.
  archived <- read.csv(file.path(reference,"forecasts.csv"))
  archived <- archived[archived$case %in% config$cases,]
  metrics <- c(mae="test_MAE",rmse="test_RMSE",nlp="mean_neg_log_prob",coverage="coverage90",width="width90")
  forecast <- do.call(rbind,lapply(names(metrics),function(m) {
    a <- scores[scores$metric==metrics[[m]],c("case","method","n","mean","sd")]
    if(m=="coverage") a[c("mean","sd")] <- 100*a[c("mean","sd")]
    b <- data.frame(archived[c("case","method")],n=50L,mean=archived[[paste0(m,"_mean")]],sd=archived[[paste0(m,"_sd")]])
    rbind(data.frame(b,model="published vanilla",metric=m),data.frame(a,model="adaptive",metric=m))
  }))
  folder <- file.path(config$output,if(flat)"reports" else "summary","rep-001-050","adaptive")
  if(length(config$cases)<4L) folder <- file.path(folder,paste(sort(config$cases),collapse="_"))
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  write <- function(x,name) bdynets::bdynets_atomic_write(file.path(folder,name),function(p) write.csv(x,p,row.names=FALSE))
  write(forecast,"published-comparison-forecasts.csv")
  original <- read.csv(file.path(reference,"structure.csv"))
  cases <- c(config$cases,if(length(config$cases)==4L)"Overall")
  structure <- original[original$case %in% cases,]; structure$model <- "published vanilla"
  for (id in cases) for (method in c("GLS","GLSS")) for (m in c("signed","excluded")) {
    metric <- if(m=="signed") "cross_both_signs" else "cross_FP"
    scale <- if(m=="signed") 100/58 else -100/812
    z <- scores[scores$method==method & scores$metric==metric & (scores$case==id | id=="Overall"),]
    stopifnot(nrow(z)>0L,all(z$n==50L))
    n <- sum(z$n); mu <- weighted.mean(z$mean,z$n)
    pooled_sd <- sqrt(sum((z$n-1L)*z$sd^2 + z$n*(z$mean-mu)^2)/(n-1L))
    structure <- rbind(structure,data.frame(metric=m,method=method,case=id,
      mean=if(m=="signed")scale*mu else 100+scale*mu,sd=abs(scale)*pooled_sd,model="adaptive"))
  }
  write(structure,"published-comparison-structure.csv")
  message("Published and adaptive aggregate comparisons: ",folder)
}
