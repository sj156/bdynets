path <- normalizePath(gsub("~+~"," ",sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]),fixed=TRUE))
source(file.path(dirname(path),"environment.R"))
out <- commandArgs(TRUE)[1]
source(file.path(dirname(path),"evaluation.R"))
d <- readRDS(file.path(project,"data/workday-input.rds"))
fit <- readRDS(file.path(out,"fit_index.rds"))
cfg <- fit$control
stopifnot(isTRUE(all.equal(cfg$discount_grid,(2:9)/10)),all(cfg$discount_prior==1/8),
          cfg$n_iter==20000,cfg$burn_mcmc==15000,all(table(fit$pairs$lag)==438),
          all(table(getFromNamespace(".gls_general_chain_ids","bdynets")(fit))==5000))
full <- read.csv(file.path(out,"path_predictions.csv"))
full <- full[full$model=="GLS",]
sparse <- read.csv(file.path(out,"edgewise","predictions.csv"))
summary <- lapply(list(full,sparse),function(z) {
    z <- z[order(z$series,z$row),]
    stopifnot(identical(as.integer(z$row),rep(d$split$test,ncol(d$Y))),
              identical(as.integer(z$series),rep(seq_len(ncol(d$Y)),each=length(d$split$test))),
              identical(z$valid,as.vector(d$quality_mask[d$split$test,])),sum(z$valid)==51544,
              all(z$observed[z$valid]==d$Y_raw[cbind(z$row,z$series)][z$valid]),
              all(is.finite(z$mean_intensity)),all(is.finite(z$log_score[z$valid])))
    z
})
combined <- do.call(rbind,summary)
scores <- score_frames(combined)
reference <- read.csv(file.path(out,"edgewise","test_metrics.csv"))
stopifnot(isTRUE(all.equal(scores[order(scores$Method),-1],reference[order(reference$Method),-1],check.attributes=FALSE,tolerance=1e-8)))
atomic_csv(combined,file.path(out,"predictions.csv"));atomic_csv(scores,file.path(out,"test_metrics.csv"))
atomic_csv(do.call(rbind,lapply(split(combined,combined$date),function(z)cbind(date=z$date[1],score_frames(z)))),
           file.path(out,"test_metrics_by_day.csv"))
status(out,"complete","GLS and edgewise GLSS verified on 51,544 matching test observations.")
print(scores)
