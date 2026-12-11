root <- "D:/research/work/BDCN/divvy simulation"
out <- file.path(root,"results/gls_pilot_benchmarks_20261211")
.libPaths(c(file.path(root,c(".R-library-bdynets","runtime/study2-graph-laplace-20261201/library",
  "runtime/R-library-posterior-20261114","runtime/study4-four-metrics-20261204/library",".R-library-tests")),.libPaths()))
stopifnot(file.exists(file.path(out,"R_COMPLETE")),file.exists(file.path(out,"NEURAL_COMPLETE")))
input <- readRDS(file.path(out,"input.rds"));obs <- input$Y[input$split$test,,drop=FALSE]
score <- function(fc) {
  mu <- fc$mean;stopifnot(identical(dim(mu),dim(obs)),all(is.finite(mu)),all(mu>=0))
  safe <- pmax(mu,1e-8)
  dev <- safe-obs;positive <- obs>0
  dev[positive] <- dev[positive]+obs[positive]*log(obs[positive]/safe[positive])
  data.frame(MAE=mean(abs(mu-obs)),RMSE=sqrt(mean((mu-obs)^2)),Poisson_deviance=2*mean(dev),
    NLPD=if(is.null(fc$logprob))NA_real_ else -mean(fc$logprob),
    coverage95=if(is.null(fc$lower))NA_real_ else mean(obs>=fc$lower&obs<=fc$upper),
    interval_width=if(is.null(fc$lower))NA_real_ else mean(fc$upper-fc$lower))
}
forecasts <- readRDS(file.path(out,"R_forecasts.rds"));results <- list();cells <- list()
cell_table <- function(fc,model,seed=NA_integer_)data.frame(model=model,seed=seed,
  date=rep(input$dates[input$split$test],ncol(obs)),region=rep(colnames(obs),each=nrow(obs)),
  observed=as.vector(obs),prediction=as.vector(fc$mean))
for(nm in names(forecasts)) {
  z <- score(forecasts[[nm]]);z$model <- nm;z$seeds <- 1L
  z$MAE_sd <- z$RMSE_sd <- z$Poisson_deviance_sd <- NA_real_
  results[[nm]] <- z;cells[[nm]] <- cell_table(forecasts[[nm]],nm)
}
seed_scores <- list();neural_means <- list()
manifest <- jsonlite::read_json(file.path(out,"neural_manifest.json"),simplifyVector=TRUE)
for(model in c("STGCN","Graph WaveNet")) {
  byseed <- list();means <- list()
  for(seed in manifest$seeds) {
    file <- file.path(out,"neural",gsub(" ","_",model),seed,"test_mean.csv")
    fc <- list(mean=as.matrix(read.csv(file,header=FALSE)))
    row <- score(fc);row$model <- model;row$seed <- seed
    byseed[[as.character(seed)]] <- row;means[[as.character(seed)]] <- fc$mean
    cells[[paste(model,seed)]] <- cell_table(fc,model,seed)
  }
  scores <- do.call(rbind,byseed)
  seed_scores[[model]] <- scores
  result <- data.frame(MAE=mean(scores$MAE),RMSE=mean(scores$RMSE),Poisson_deviance=mean(scores$Poisson_deviance),
    NLPD=NA_real_,coverage95=NA_real_,interval_width=NA_real_,model=model,seeds=nrow(scores),
    MAE_sd=sd(scores$MAE),RMSE_sd=sd(scores$RMSE),Poisson_deviance_sd=sd(scores$Poisson_deviance))
  results[[model]] <- result
  neural_means[[model]] <- Reduce(`+`,means)/length(means)
}
scores <- do.call(rbind,results);rownames(scores) <- NULL
scores <- scores[order(scores$MAE),]
write.csv(scores,file.path(out,"comparison_2015.csv"),row.names=FALSE)
write.csv(do.call(rbind,seed_scores),file.path(out,"neural_seed_scores.csv"),row.names=FALSE)
write.csv(do.call(rbind,cells),file.path(out,"all_test_predictions.csv"),row.names=FALSE)
pnar <- readRDS(file.path(out,"PNAR_candidates.rds"))
pnar_scores <- do.call(rbind,lapply(names(pnar),function(nm)cbind(candidate=nm,score(pnar[[nm]]$test))))
write.csv(pnar_scores,file.path(out,"PNAR_all_candidates_test.csv"),row.names=FALSE)
main <- scores[!scores$model %in% c("Seasonal_naive","Smoothed_training_mean"),]
png(file.path(out,"figures/method_comparison.png"),width=2100,height=1050,res=150)
par(mfrow=c(1,3),mar=c(10,4,3,1))
labels <- sub("PNAR_selected_logPNAR1_pooled","PNAR(1) pooled",main$model)
for(metric in c("MAE","RMSE","Poisson_deviance")) {
  sdcol <- paste0(metric,"_sd");errors <- main[[sdcol]];errors[is.na(errors)] <- 0
  bars <- barplot(main[[metric]],names.arg=labels,las=2,col=ifelse(main$model %in% c("GLS","GLSS"),"#0072B2","#E69F00"),
    ylim=c(0,max(main[[metric]]+errors)*1.15),ylab=metric,main=paste("2015",metric),cex.names=.85)
  for(j in which(errors>0))arrows(bars[j],main[[metric]][j]-errors[j],bars[j],main[[metric]][j]+errors[j],angle=90,code=3,length=.06)
}
dev.off()
png(file.path(out,"figures/monthly_forecasts.png"),width=1800,height=1000,res=150)
par(mfrow=c(1,2),mar=c(5,4,3,1))
dates <- input$dates[input$split$test]
pnar_name <- grep("^PNAR_selected_",names(forecasts),value=TRUE)
curves <- c(list(Observed=rowSums(obs)),lapply(forecasts[c("GLS","GLSS",pnar_name,"sa-PGSS")],function(z)rowSums(z$mean)),
  lapply(neural_means,rowSums))
names(curves)[names(curves)==pnar_name] <- "PNAR(1) pooled"
matplot(dates,do.call(cbind,curves),type="l",lty=1,col=seq_along(curves),lwd=c(2,rep(1,length(curves)-1)),xlab="2015 month",ylab="Total counts",main="Sequential one-step forecasts")
legend("topleft",legend=names(curves),col=seq_along(curves),lty=1,bty="n",cex=.7,ncol=2)
hist(as.vector(obs),breaks=seq(-.5,max(obs)+.5,by=1),col="#56B4E9",main="2015 observed counts",xlab="Monthly burglaries per area")
dev.off()
gls_diag <- read.csv(file.path(dirname(input$gls_fit),"diagnostics_globals.csv"))
chi <- gls_diag[gls_diag$variable=="chi",]
jsonlite::write_json(list(regions=ncol(obs),test_months=nrow(obs),test_cells=length(obs),
  training_months=36L,validation_months=12L,test_year=2015L,exploratory=TRUE,
  neural_seeds=length(manifest$seeds),neural_metrics="Mean and SD of per-seed scores; no seed selected using test outcomes",
  point_metrics="Common cells and rolling one-step. GLS, PNAR and sa-PGSS use predictive means; neural methods output count point forecasts trained with MAE",
  probabilistic_metrics="Native GLS/GLSS Poisson mixtures, log-linear PNAR Poisson, sa-PGSS NB mixtures; neural point forecasts have no native NLPD or intervals",
  test_zero_fraction=mean(obs==0),test_mean_count=mean(obs),
  diagnostic_zero_forecast_MAE=mean(obs),diagnostic_zero_forecast_RMSE=sqrt(mean(obs^2)),
  GLS_chi_rhat=chi$rhat,GLS_chi_bulk_ESS=chi$ess_bulk,GLS_chi_tail_ESS=chi$ess_tail,
  GLS_diagnostic_status="Not all parameters converged; predictive ranking is exploratory"),
  file.path(out,"comparison_design.json"),auto_unbox=TRUE,pretty=TRUE)
writeLines("COMPLETE",file.path(out,"COMPLETE"));print(scores)
