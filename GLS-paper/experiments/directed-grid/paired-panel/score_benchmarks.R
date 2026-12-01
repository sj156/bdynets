# Score original point forecasts on the same 300 x 24 observations as the GLS fits.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
root <- args[1L]
base_cases <- c("physical_static","physical_dynamic","mixed_static","mixed_dynamic")
cases <- c(base_cases,paste0(base_cases,"_q015"))
deviance <- function(y, mu) {
  loss <- mu - y
  pos <- y > 0
  loss[pos] <- loss[pos] + y[pos] * log(y[pos]/mu[pos])
  2 * mean(loss)
}
read_table <- function(path) read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)

get_case <- function(case) {
  input_path <- file.path(root, "inputs", paste0(case, ".rds"))
  input <- readRDS(input_path)
  folder <- file.path(root, "benchmarks", case)
  checksum <- unname(tools::md5sum(input_path))
  stopifnot(identical(readLines(file.path(folder,"input_md5.txt")), checksum))
  te <- input$split$test
  Y <- input$Y[te,,drop=FALSE]
  truth <- input$truth_lambda[te,,drop=FALSE]
  tag <- sprintf("%.2f", input$signal)
  sa <- read_table(file.path(folder, "sa_pgss_benchmark", "sa_pgss_test_predictions.csv"))
  neural <- read_table(file.path(folder, "deep_benchmarks", "deep_test_predictions.csv"))
  pnar <- read_table(file.path(folder, "pnar_test_predictions.csv"))
  tuning <- read_table(file.path(folder,"sa_pgss_benchmark",paste0("selected_hyperparameters_signal_",tag,".csv")))
  grid <- read_table(file.path(folder,"sa_pgss_benchmark",paste0("validation_grid_signal_",tag,".csv")))
  stopifnot(identical(sort(unique(pnar$Model)),c("PNAR(1)","PNAR(2)")),
            identical(sort(unique(neural$Model)),c("Graph WaveNet","STGCN")),
            identical(unique(sa$Model),"sa-PGSS (paper-based reproduction)"),
            nrow(tuning)==ncol(Y), nrow(grid)==84L, all(tuning$candidate_index %in% grid$candidate_index),
            all(sa$signal==input$signal), all(neural$signal==input$signal),
            all(c("PredictiveMedian","Lower95","Upper95") %in% names(sa)))
  quality <- function(method, mean_prediction, median_or_point, rule, native = NULL) {
    stopifnot(length(mean_prediction)==length(Y),all(is.finite(mean_prediction) & mean_prediction > 0),
              length(median_or_point)==length(Y),all(is.finite(median_or_point)))
    ans <- data.frame(case_id=case,signal=input$signal,method=method,observations=length(Y),
      test_deviance=deviance(as.vector(Y),as.vector(mean_prediction)),
      count_MAE=mean(abs(as.vector(Y)-as.vector(median_or_point))),
      count_MAE_forecast_mean_or_point=mean(abs(as.vector(Y)-as.vector(mean_prediction))),
      intensity_RMSE=sqrt(mean((as.vector(truth)-as.vector(mean_prediction))^2)),
      MAE_forecast=rule,input_md5=checksum)
    if (!is.null(native)) {
      check <- c(ans$test_deviance-native$PoissonDeviance,
                 ans$count_MAE_forecast_mean_or_point-native$MAECount,
                 ans$intensity_RMSE-native$RMSEIntensity)
      stopifnot(length(check)==3L,all(abs(check)<1e-4))
    }
    ans
  }
  score <- function(d, name, native=NULL) {
    d <- d[d$Model == name, ,drop=FALSE]
    series <- match(d$Edge,colnames(Y))
    step <- match(d$Time,te)
    idx <- step + (series-1L)*nrow(Y)
    stopifnot(!anyNA(idx),identical(sort(idx),seq_along(Y)))
    d <- d[order(idx),,drop=FALSE]
    stopifnot(all(d$Observed==as.vector(Y)),
              all(abs(d$TrueIntensity-as.vector(truth)) < 1e-5*pmax(1,as.vector(truth))))
    if (startsWith(name, "PNAR")) {
      median <- qpois(0.5,d$Prediction)
      rule <- "Poisson median"
    } else if (startsWith(name, "sa-PGSS")) {
      median <- d$PredictiveMedian
      rule <- "particle predictive count median"
    } else {
      median <- d$Prediction
      rule <- "native point forecast"
    }
    quality(name,d$Prediction,median,rule,native)
  }
  sa_metrics <- read_table(file.path(folder,"sa_pgss_benchmark","sa_pgss_benchmark_performance.csv"))
  deep <- read_table(file.path(folder,"deep_benchmarks","deep_predictive_performance.csv"))
  info <- jsonlite::read_json(file.path(folder,"deep_benchmarks","deep_benchmark_manifest.json"),
                              simplifyVector=TRUE)
  runs <- info$runs
  config <- info$configuration
  stopifnot(identical(sort(runs$Model), c("Graph WaveNet","STGCN")),
            all(runs$signal==input$signal),all(runs$PointForecastOnly),
            config$max_epochs==180L,config$patience==24L,config$history==12L,
            config$train_end==max(input$split$train),
            config$validation_end==max(input$split$validation),config$total==max(te))
  training <- data.frame(case_id=case,model=runs$Model,seed=runs$seed,
    best_epoch=runs$BestEpoch,validation_MAE=runs$ValidationMAECount,
    max_epochs=config$max_epochs,patience=config$patience,history=config$history,
    precision="float32",device=info$device,torch_version=info$torch_version,
    seconds=runs$RuntimeSeconds,source_commit=runs$source_commit)
  external <- rbind(score(pnar,"PNAR(1)"),score(pnar,"PNAR(2)"),score(sa,unique(sa$Model),sa_metrics),
    score(neural,"STGCN",deep[deep$Model=="STGCN",]),score(neural,"Graph WaveNet",deep[deep$Model=="Graph WaveNet",]))
  fitted <- c("lasso","static_physical","dynamic_constant","dynamic_physical")
  fits <- file.path(root,"fits",case,fitted,"score.rds")
  existing <- lapply(which(file.exists(fits)),function(i) {
    saved <- readRDS(fits[i])
    label <- if (fitted[i]=="lasso") "validation_min" else "paired_1se"
    pr <- saved$predictions[[label]]
    stopifnot(identical(saved$input_md5,checksum),identical(saved$test_rows,te))
    row <- quality(fitted[i],pr$mu,pr$median,
      if(fitted[i]=="lasso") "Poisson median" else "posterior predictive count median")
    recorded <- saved$scores[saved$scores$summary==label,]
    stopifnot(abs(row$test_deviance-recorded$test_deviance)<1e-9,
      abs(row$intensity_RMSE-recorded$intensity_RMSE)<1e-9,
      abs(row$count_MAE-recorded$count_MAE)<1e-9)
    row
  })
  list(external=external,study=do.call(rbind,existing),training=training,
       filter_parameters=data.frame(case_id=case,tuning,check.names=FALSE))
}
scores <- lapply(cases, get_case)
out <- file.path(root,"evaluation")
dir.create(out, showWarnings=FALSE,recursive=TRUE)
external <- do.call(rbind,lapply(scores,"[[","external"))
write.csv(external,file.path(out,"external_benchmark_scores.csv"),row.names=FALSE)
comparison <- do.call(rbind,lapply(scores,function(s) rbind(s$study,s$external)))
write.csv(comparison,file.path(out,"benchmark_comparison.csv"),row.names=FALSE)
write.csv(do.call(rbind,lapply(scores,"[[","training")),
          file.path(out,"neural-training.csv"),row.names=FALSE)
write.csv(do.call(rbind,lapply(scores,"[[","filter_parameters")),
          file.path(out,"sa-pgss-selection.csv"),row.names=FALSE)
message("Verified ", nrow(external), " external fits on ", nrow(comparison), " method/condition rows.")
