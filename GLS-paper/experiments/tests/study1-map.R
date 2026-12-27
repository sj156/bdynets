# Check the planned workload, map neutrality and matched report without simulation fitting.
path <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE))
here <- dirname(dirname(normalizePath(gsub("~+~"," ",path,fixed=TRUE))))
entry <- file.path(here,"study1-map.R")
local({
  env <- new.env(parent=globalenv())
  env$commandArgs <- function(trailingOnly=FALSE, ...) {
    if (trailingOnly) c("plan",tempdir()) else paste0("--file=",entry)
  }
  sys.source(entry,env)
  panels <- env$panel(1L)
  cfg <- env$configure(panels$seed)
  stopifnot(identical(cfg$nb_size_prior,bdynets:::.gls_launcher_prior()),!cfg$hybrid_sampler,cfg$n_chains==4L,cfg$n_iter==17000L,cfg$burn_mcmc==2000L)
  correct <- env$weights(panels$correct,FALSE)
  flat <- env$weights(panels$displaced,TRUE)
  self <- correct$target==correct$source
  stopifnot(identical(flat$affinity[self],correct$affinity[self]),
    length(unique(flat$affinity[!self]))==1L,
    abs(sum(log(flat$affinity)))<1e-10,
    max(abs(flat$affinity-env$weights(panels$correct,TRUE)$affinity))<1e-12)
  source(file.path(here,"01-graph-error","report.R"),local=TRUE)
  # Use displaced scores as a stand-in to unit-test pairing, never as results.
  jobs <- lapply(c(2L,1L),function(i) {
    x <- subset(env$arch,replicate==i & method=="gls" & scenario=="T50-error25")
    x$scenario <- "neutral"
    list(replicate=i,scores=x,diagnostics=data.frame(Converged=TRUE,SplitRhat=1,ESS=500))
  })
  t <- map_report(env$arch,jobs,tempfile())
  same <- subset(t$paired,map=="Displaced" & reference=="Neutral")
  stopifnot(all(same$ties==2L),all(same$mean==0),all(same$se==0),
    inherits(try(map_report(env$archive,c(jobs,jobs),tempfile()),silent=TRUE),"try-error"))
})
