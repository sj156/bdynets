# Export one frozen input and fit Simulation 1's two edge-specific PNAR models.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
input <- readRDS(args[1L])
folder <- args[2L]
dir.create(folder, showWarnings = FALSE, recursive = TRUE)
hash <- unname(tools::md5sum(args[1L]))
id_file <- file.path(folder, "input_md5.txt")
if (file.exists(id_file)) stopifnot(identical(readLines(id_file), hash))
study <- function(s) getFromNamespace(paste0(".gls_study_", s), "bdynets")
Y <- input$Y
tr <- input$split$train
te <- input$split$test
stopifnot(identical(dim(Y), c(1800L, 24L)), identical(tr, 1:1200),
          identical(input$split$validation, 1201:1500), identical(te, 1501:1800),
          identical(colnames(Y), as.character(input$graph$edges$name)))
cfg <- bdynets::gls_study_control("full")
view <- list(simulation = list(Y = Y, lambda = input$truth_lambda, signal = input$signal),
             split = input$split, covariates = input$covariates)
study("export_benchmark_data")(list(view), input$graph, cfg, folder)
raw <- log1p(rbind(tail(input$pre_history,1L), head(Y, -1L)))
X <- study("standardize_from_train")(raw, tr)$X
pred <- lapply(1:2, function(order) {
  f <- study("fit_pnar")(Y, X, input$covariates, tr, input$graph$W, order)
  mu <- study("predict_pnar")(f, te, cfg)$mean
  stopifnot(identical(dim(mu), c(length(te), ncol(Y))), all(is.finite(mu)), all(mu > 0))
  data.frame(Time = rep(te, ncol(Y)), Edge = rep(colnames(Y), each=length(te)),
    Observed = as.vector(Y[te,]), TrueIntensity = as.vector(input$truth_lambda[te,]),
    Prediction = as.vector(mu), Model = sprintf("PNAR(%d)", order))
})
write.csv(do.call(rbind,pred), file.path(folder, "pnar_test_predictions.csv"), row.names=FALSE)
writeLines(hash, id_file)
