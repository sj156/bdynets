#!/usr/bin/env Rscript
# Score a completed fit on frozen validation/test windows and the two training regimes.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 2:4)
file_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
here <- dirname(normalizePath(gsub("~+~"," ",file_arg,fixed=TRUE)))
source(file.path(here,"driver-options.R"))
scripts <- normalizePath(Sys.getenv("BDYNETS_GRID_SCRIPTS", file.path(here,
  "..", "directed-grid", "paired-panel", "scripts")),winslash="/", mustWork=TRUE)
for(s in c("fit_panel.R","grid_recovery.R","grid_forecast.R","select_dss.R"))
  sys.source(file.path(scripts,s), envir=environment())
data_file <- normalizePath(args[1L],winslash="/",mustWork=TRUE)
type <- match.arg(args[2L], c("dynamic", "adaptive"))
formal <- match.arg(if(length(args)>=3L) args[3L] else "formal",c("formal","smoke"))=="formal"
folder <- s4_gls_dir(dirname(data_file),if(formal) "methods" else "smoke-methods",type)
fit_folder <- folder
if (length(args)==4L) {
  folder <- args[4L]
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
}
lock <- filelock::lock(file.path(folder,"score.lock"),timeout=0L)
if(is.null(lock)) stop("Score in use")
input <- readRDS(data_file)
compact_fit <- readRDS(file.path(fit_folder,"fit.rds"))
stopifnot(identical(type == "adaptive", identical(compact_fit$control$baseline_pooling,"adaptive")),
          identical(compact_fit$input_md5, unname(tools::md5sum(data_file))))
draw_dir <- if (!is.null(compact_fit$draw_store) && !dir.exists(compact_fit$draw_store$path))
  file.path(fit_folder,"draws",basename(compact_fit$draw_store$path)) else NULL
fit <- bdynets::gls_load_draws(compact_fit,draw_dir=draw_dir)
cfg <- fit$control; tr <- fit$split$train; va <- fit$split$validation; te <- fit$split$test
pairs <- fit$pairs
study <- asNamespace("bdynets")
seed <- function(label) bdynets::gls_study_seed(label,0,cfg)
amplitude <- identical(cfg$selection, "amplitude")
if (amplitude) {
  screen <- bdynets::gls_screen(fit)
  write.csv(screen, file.path(folder, "amplitude-screen.csv"), row.names=FALSE)
  decision <- c(continuous=1L)
  # Only the structural decisions use the mask. Forecasts use the full network.
  path <- list(D=matrix(1,nrow(pairs),1L),support=matrix(screen$selected,ncol=1L))
  chain_support <- vapply(split(seq_along(fit$chain_id),fit$chain_id), function(ix)
    bdynets::gls_screen(fit$amplitude[ix,,drop=FALSE],cfg$delta_A,cfg$c_A)$selected,
    logical(nrow(pairs)))
} else {
  path <- study$.gls_study_build_dss_path(fit, fit$X[tr,,drop=FALSE], fit$covariates[tr,,drop=FALSE],
                                          fit$Y[tr,,drop=FALSE],0,cfg)
  validation_id <- study$balanced_indices(fit$chain_id, cfg$dss_validation_draws,seed("DSS validation draws"))
  valid_fit <- fit
  valid_fit$split$test <- integer()
  validation_predict <- grid_predictor(valid_fit,scripts,environment(),validation_id,seed("DSS validation CRN"))
  by_chain <- split(seq_along(validation_id),fit$chain_id[validation_id])
  loss <- matrix(NA_real_,length(va),length(path$size))
  chain_loss <- lapply(by_chain,function(i) loss)
  for(j in seq_along(path$size)){
    lambda <- validation_predict(path$D[,j])
    loss[,j] <- rowMeans(study$poisson_deviance(fit$Y[va,,drop=FALSE],rowMeans(lambda,dims=2L)))
    for(ch in names(by_chain)) {
      mu <- rowMeans(lambda[,,by_chain[[ch]],drop=FALSE],dims=2L)
      chain_loss[[ch]][,j] <- rowMeans(study$poisson_deviance(fit$Y[va,,drop=FALSE],mu))
    }
  }
  select <- function(x) select_divvy_dss_path(x,path$size,block=8L)
  rule <- select(loss)
  full <- which(path$type=="continuous full")
  stopifnot(length(full)==1L)
  eligible <- which(rule$loss<=(1+cfg$dss_predictive_tolerance)*rule$loss[full])
  sensitivity <- eligible[order(path$size[eligible],rule$loss[eligible],eligible)[1L]]
  decision <- c(continuous=full,paired_1se=rule$pick,tolerance_007=sensitivity)
  write.csv(data.frame(candidate=seq_along(path$size),n_selected=path$size,validation_deviance=rule$loss,
                       paired_se=rule$paired_se,one_se_choice=seq_along(path$size)==rule$pick,
                       tolerance_choice=seq_along(path$size)==sensitivity),
            file.path(folder,"validation-path.csv"),row.names=FALSE)
  rm(validation_predict,lambda,valid_fit); invisible(gc())
  chain_choices <- vapply(chain_loss,function(x) select(x)$pick,integer(1))
  chain_support <- path$support[,chain_choices,drop=FALSE]
  colnames(chain_support) <- names(chain_choices)
}
test_id <- study$balanced_indices(fit$chain_id,cfg$predictive_draws,seed("protocol paired test draws"))
test_predict <- grid_predictor(fit,scripts,environment(),test_id,seed("protocol paired test states"))
positions <- length(va)+seq_along(te)
truth <- readRDS(file.path(dirname(data_file),"truth.rds"))
positions_matrix <- cbind(pairs$target,pairs$source)
actual_pre <- truth$A_pre[positions_matrix]; actual_post <- truth$A_post[positions_matrix]
cross <- pairs$target!=pairs$source; active <- actual_pre!=0
stopifnot(identical(actual_pre,-actual_post),sum(active & cross)==58L,sum(active & !cross)==2L)
before <- tr<truth$change_response
stopifnot(sum(before)==150L,sum(!before)==150L)
theta <- grid_training_estimate(fit,length(tr))$theta
# Finite contrast in log mean for a source increasing from raw count zero to one.
convert <- log(2)/fit$scaler$scale[pairs$source]
initial <- rowMeans(theta[,before,drop=FALSE])*convert
final <- rowMeans(theta[,!before,drop=FALSE])*convert

forecasts <- list(); scores <- list(); detail <- list()
safe_ratio <- function(a,b) if(b>0) a/b else NA_real_
source(file.path(here,"predictive_intervals.R"))
distribution_scores <- list()
for(j in unique(decision)) {
  rates <- test_predict(path$D[,j])[positions,,,drop=FALSE]
  mu <- rowMeans(rates,dims=2L)
  forecasts[[as.character(j)]] <- mu
  observed <- fit$Y[te,,drop=FALSE]
  bounds <- count_mixture_intervals(rates,c(.05,.95),fit$nb_size[test_id])
  distribution_scores[[as.character(j)]] <- data.frame(
    test_RMSE=sqrt(mean((observed-mu)^2)),
    mean_neg_log_prob=mean(bdynets::gls_dss_validation_loss(observed,rates,"mean_neg_log_prob",nb_size=fit$nb_size[test_id])),
    coverage90=mean(observed >= bounds$lower & observed <= bounds$upper),
    width90=mean(bounds$upper-bounds$lower))
}
for(label in names(decision)) {
  j <- unname(decision[label])
  retained <- path$support[,j]
  mult <- path$D[,j]
  pre <- mult*initial; post <- mult*final
  mu <- forecasts[[as.character(j)]]
  correct <- retained & active & sign(pre)==sign(actual_pre) & sign(post)==sign(actual_post)
  row <- data.frame(method=paste0("gls-",type),decision=label,
           test_MAE=mean(abs(fit$Y[te,,drop=FALSE]-mu)),
           test_deviance=mean(study$poisson_deviance(fit$Y[te,,drop=FALSE],mu)),
           cross_TP=sum(cross & retained & active),cross_FP=sum(cross & retained & !active),
           cross_precision=safe_ratio(sum(cross & retained & active),sum(cross & retained)),
           cross_recall=sum(cross & retained & active)/58,cross_both_signs=sum(cross & correct),
           cross_both_signs_fraction=sum(cross & correct)/58,
           self_TP=sum(!cross & retained & active),self_FP=sum(!cross & retained & !active),
           self_both_signs=sum(!cross & correct),
           cross_effect_RMSE=sqrt(mean(c((pre[cross]-actual_pre[cross])^2,(post[cross]-actual_post[cross])^2))))
  row <- cbind(row,distribution_scores[[as.character(j)]])
  scores[[label]] <- row
  detail[[label]] <- data.frame(decision=label,target=pairs$target,source=pairs$source,
     selected=retained,true_pre=actual_pre,true_post=actual_post,
     estimated_pre=pre,estimated_post=post)
}
write.csv(do.call(rbind,scores),file.path(folder,"scores.csv"),row.names=FALSE)
write.csv(do.call(rbind,detail),file.path(folder,"pairs.csv"),row.names=FALSE)
diag <- bdynets::gls_diagnostics(fit)
write.csv(diag,file.path(folder,"diagnostics.csv"),row.names=FALSE)
agree <- combn(colnames(chain_support),2L)
overlap <- apply(agree,2L,function(ch) {
  supports <- chain_support[,ch,drop=FALSE]
  safe_ratio(sum(rowSums(supports)==2L),sum(rowSums(supports)>0L))
})
write.csv(data.frame(chain1=agree[1,],chain2=agree[2,],jaccard=overlap),
          file.path(folder,"support-agreement.csv"),row.names=FALSE)
saveRDS(list(panel_md5=compact_fit$input_md5, selection=cfg$selection, decisions=decision, predictions=forecasts,
             train=tr,validation=va,test=te),file.path(folder,"scored.rds"))
print(do.call(rbind,scores))
