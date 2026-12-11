root <- "D:/research/work/BDCN/divvy simulation"
out <- file.path(root,"results/gls_lags_1_3_12_chi5_discount050_099_20261211")
parent <- file.path(root,"results/gls_lags_1_3_12_chi5_20261211/B_chi5")
bench <- file.path(root,"results/gls_pilot_benchmarks_20261211")
.libPaths(c(file.path(out,"library"),file.path(root,c(".R-library-bdynets",
  "runtime/study2-graph-laplace-20261201/library","runtime/R-library-posterior-20261114",
  "runtime/study4-four-metrics-20261204/library",".R-library-tests")),.libPaths()))
Sys.setenv(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
library(bdynets)
fit <- readRDS(file.path(out,"fit.rds"));input <- readRDS(file.path(out,"input.rds"));sp <- input$split
cfg <- fit$control;cfg$predictive_draws <- 2000L
cfg$dss_max_draws <- 800L;cfg$dss_validation_draws <- 600L;cfg$dss_n_lambda <- 50L
pred <- predict(fit,rows=sp$test,conditioning_rows=sp$validation,control=cfg)
dss <- gls_experiment_dss(fit,sp$validation,block_length=3L,control=cfg)
sparse <- predict(fit,rows=sp$test,conditioning_rows=sp$validation,d=dss$d,control=cfg,label="GLSS chi5 benchmark")
obs <- fit$Y[sp$test,,drop=FALSE]
forecasts <- list(GLS=gls_poisson_mixture_forecast(pred$lambda,obs,draws=pred$y),
  GLSS=gls_poisson_mixture_forecast(sparse$lambda,obs,draws=sparse$y))
saveRDS(forecasts,file.path(out,"test_forecasts.rds"))
saveRDS(list(dss=dss,control=cfg),file.path(out,"GLSS_selection.rds"))
write.csv(cbind(fit$pairs,selected=dss$d>cfg$dss_zero_tolerance,multiplier=dss$d),file.path(out,"GLSS_selected_terms.csv"),row.names=FALSE)
old_scores <- read.csv(file.path(bench,"comparison_2015.csv"))
new_scores <- old_scores[match(c("GLS","GLSS"),old_scores$model),]
for(j in seq_len(nrow(new_scores))) {
  fc <- forecasts[[new_scores$model[j]]];mu <- pmax(fc$mean,1e-8)
  dev <- mu-obs;positive <- obs>0;dev[positive] <- dev[positive]+obs[positive]*log(obs[positive]/mu[positive])
  new_scores$MAE[j] <- mean(abs(fc$mean-obs));new_scores$RMSE[j] <- sqrt(mean((fc$mean-obs)^2))
  new_scores$Poisson_deviance[j] <- 2*mean(dev);new_scores$NLPD[j] <- -mean(fc$logprob)
  new_scores$coverage95[j] <- mean(obs>=fc$lower&obs<=fc$upper);new_scores$interval_width[j] <- mean(fc$upper-fc$lower)
}
new_scores$model <- paste0(new_scores$model,"_discount050_099")
old_scores$model[old_scores$model %in% c("GLS","GLSS")] <- paste0(old_scores$model[old_scores$model %in% c("GLS","GLSS")],"_discount090_099")
combined <- rbind(old_scores,new_scores);combined <- combined[order(combined$MAE),]
write.csv(combined,file.path(out,"benchmark_comparison_2015.csv"),row.names=FALSE)
write.csv(rbind(old_scores[grepl("discount090_099",old_scores$model),],new_scores),file.path(out,"prediction_comparison_2015.csv"),row.names=FALSE)
old_diag <- read.csv(file.path(parent,"diagnostics_globals.csv"));new_diag <- read.csv(file.path(out,"diagnostics_globals.csv"))
comparison <- do.call(rbind,lapply(new_diag$variable,function(nm){
  a <- old_diag[old_diag$variable==nm,];b <- new_diag[new_diag$variable==nm,]
  data.frame(parameter=nm,old_mean=a$mean,new_mean=b$mean,old_rhat=a$rhat,new_rhat=b$rhat,
    old_bulk_ESS=a$ess_bulk,new_bulk_ESS=b$ess_bulk,old_tail_ESS=a$ess_tail,new_tail_ESS=b$ess_tail)
}))
write.csv(comparison,file.path(out,"diagnostic_comparison.csv"),row.names=FALSE)
occ <- read.csv(file.path(out,"discount_occupancy.csv"))
png(file.path(out,"figures/discount_posterior.png"),width=1600,height=850,res=150)
par(mar=c(5,4,3,1));barplot(occ$probability,names.arg=sprintf("%.3f",occ$discount),col="#0072B2",
  xlab="Discount grid point",ylab="Posterior occupancy",main="GLS discount grid 0.50-0.99")
abline(h=.1,lty=2,col="#D55E00");dev.off()
jsonlite::write_json(list(discount_grid=fit$control$discount_grid,discount_prior=fit$control$discount_prior,
  discount_posterior_mean=mean(readRDS(file.path(out,"global_draws.rds"))$draws[,"discount"]),
  probability_discount_below_090=sum(occ$probability[occ$discount<.9]),
  selected_GLSS_terms=sum(dss$d>cfg$dss_zero_tolerance),
  lags=fit$lags,chi_update_steps=cfg$chi_update_steps,n_iter=cfg$n_iter,warmup=cfg$burn_mcmc,
  test_status="2015 exploratory, already viewed; range specified by user, no test-based grid selection"),
  file.path(out,"discount_summary.json"),auto_unbox=TRUE,pretty=TRUE,digits=16)
print(comparison);print(new_scores)
