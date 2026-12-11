root <- "D:/research/work/BDCN/divvy simulation"
base <- file.path(root,"results/gls_lags_1_3_12_chi5_discount050_099_20261211")
arm <- "discount_050_099"
out <- base
.libPaths(c(file.path(base,"library"),file.path(root,c(".R-library-bdynets",
  "runtime/study2-graph-laplace-20261201/library","runtime/R-library-posterior-20261114",
  "runtime/study4-four-metrics-20261204/library",".R-library-tests")),.libPaths()))
Sys.setenv(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
library(bdynets)
input <- readRDS(file.path(base,"input.rds"));fit <- readRDS(file.path(out,"fit.rds"))
cfg <- fit$control;P <- nrow(fit$pairs);K <- ncol(fit$Y);TT <- length(fit$train_rows)
s <- gls_read_general_draws(fit,fields=c("tau","chi","discount","network_rms","alpha","gamma","B","L","beta_path","amplitude","theta_average"))
stopifnot(all(s$discount %in% cfg$discount_grid))
occupancy <- as.data.frame(table(factor(s$discount,levels=cfg$discount_grid)))
names(occupancy) <- c("discount","count")
occupancy$discount <- as.numeric(as.character(occupancy$discount))
occupancy$probability <- occupancy$count/sum(occupancy$count)
write.csv(occupancy,file.path(out,"discount_occupancy.csv"),row.names=FALSE)
N <- length(s$tau);saved <- vapply(fit$chains,function(z)z$draw_chunks$n_saved,integer(1))
stopifnot(length(unique(saved))==1L);ids <- rep(seq_along(saved),saved);groups <- split(seq_len(N),ids)
monitor <- cbind(chi=s$chi,tau=s$tau,network_RMS=s$network_rms,discount=s$discount)
alpha <- s$alpha;colnames(alpha) <- paste0("alpha_",seq_len(K));monitor <- cbind(monitor,alpha)
for(j in seq_len(dim(s$gamma)[3])) {
  z <- s$gamma[,,j];colnames(z) <- paste0("gamma",j,"_",seq_len(K));monitor <- cbind(monitor,z)
}
for(nm in c("B","amplitude","theta_average")) {
  z <- s[[nm]];colnames(z) <- paste0(nm,"_",seq_len(P));monitor <- cbind(monitor,z)
}
for(t in c(1L,as.integer(ceiling(TT/2)),TT)) {
  z <- s$B+sweep(matrix(s$L[,,1],N,P),1,s$beta_path[,t,1],"*")
  colnames(z) <- paste0("theta_t",t,"_",seq_len(P));monitor <- cbind(monitor,z)
}
cat("DIAGNOSTICS",ncol(monitor),"parameters,",saved[1],"draws per chain\n")
diagnostics <- list()
for(start in seq.int(1L,ncol(monitor),by=64L)) {
  j <- seq.int(start,min(start+63L,ncol(monitor)))
  arr <- array(NA_real_,c(saved[1],length(groups),length(j)),dimnames=list(NULL,NULL,colnames(monitor)[j]))
  for(ch in seq_along(groups))arr[,ch,] <- monitor[groups[[ch]],j,drop=FALSE]
  diagnostics[[length(diagnostics)+1L]] <- as.data.frame(posterior::summarise_draws(posterior::as_draws_array(arr)))
}
diag <- do.call(rbind,diagnostics)
diag$ess_bulk_per_second <- diag$ess_bulk/fit$elapsed
diag$ess_tail_per_second <- diag$ess_tail/fit$elapsed
diag$pass <- is.finite(diag$rhat)&diag$rhat<=1.01&is.finite(diag$ess_bulk)&diag$ess_bulk>=400&is.finite(diag$ess_tail)&diag$ess_tail>=400
write.csv(diag,file.path(out,"diagnostics_all.csv"),row.names=FALSE)
glob <- diag[diag$variable %in% c("chi","tau","network_RMS","discount"),]
write.csv(glob,file.path(out,"diagnostics_globals.csv"),row.names=FALSE)
saveRDS(list(draws=monitor[,1:4,drop=FALSE],chain=ids),file.path(out,"global_draws.rds"))
png(file.path(out,"figures/global_traces.png"),width=1800,height=1100,res=150)
par(mfrow=c(2,2),mar=c(4,4,3,1))
for(nm in c("chi","tau","network_RMS","discount")) {
  mat <- do.call(cbind,lapply(groups,function(i)monitor[i,nm]))
  matplot(mat,type="l",lty=1,col=c("#0072B2","#D55E00","#009E73","#CC79A7"),
    xlab="Post-warmup draw",ylab=nm,main=paste(arm,nm))
}
dev.off()
theta <- s$B+sweep(matrix(s$L[,,1],N,P),1,s$beta_path[,TT,1],"*")
qq <- matrixStats::colQuantiles(theta,probs=c(.025,.5,.975),useNames=FALSE)
summary <- cbind(fit$pairs,data.frame(B_mean=colMeans(s$B),theta_average_mean=colMeans(s$theta_average),
  theta_last_mean=colMeans(theta),theta_last_lower95=qq[,1],theta_last_median=qq[,2],theta_last_upper95=qq[,3]))
write.csv(summary,file.path(out,"relationship_summary.csv"),row.names=FALSE)
metadata <- do.call(rbind,lapply(fit$chains,function(z)data.frame(chain=z$chain_id,
  seconds=z$elapsed,chi_updates_per_sweep=z$chi_updates_per_sweep,
  chi_proposals=z$chi_proposals,chi_accepted=z$chi_accepted,chi_acceptance=z$chi_acceptance,
  chi_final_step=z$chi_final_step)))
write.csv(metadata,file.path(out,"chain_metadata.csv"),row.names=FALSE)
pred <- predict(fit,rows=input$split$validation)
obs <- fit$Y[input$split$validation,,drop=FALSE]
forecast <- gls_poisson_mixture_forecast(pred$lambda,obs,draws=pred$y)
scores <- data.frame(model="GLS",MAE=mean(abs(forecast$mean-obs)),RMSE=sqrt(mean((forecast$mean-obs)^2)),NLPD=-mean(forecast$logprob))
write.csv(scores,file.path(out,"validation_scores.csv"),row.names=FALSE)
saveRDS(list(prediction=pred,forecast=forecast),file.path(out,"validation_forecast.rds"))
jsonlite::write_json(list(arm=arm,regions=K,base_relationships=nrow(fit$base_pairs),lag_terms=P,
  lags=fit$lags,n_iter=cfg$n_iter,warmup=cfg$burn_mcmc,chains=length(saved),retained=N,
  chi_update_steps=cfg$chi_update_steps,discount_grid=cfg$discount_grid,discount_prior=cfg$discount_prior,sampling_seconds=fit$elapsed,
  diagnostics_pass=sum(diag$pass[diag$variable!="discount"]),diagnostics_total=sum(diag$variable!="discount")),
  file.path(out,"summary.json"),auto_unbox=TRUE,pretty=TRUE)
cat("POSTPROCESS COMPLETE\n");print(glob)
