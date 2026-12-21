# All competitors use only benchmark-input fields. The trained models receive
# neither the five-workday average nor the workday GLS lag matrices.
pems_competitor <- function(job, panel, out, scripts, cores, opt, step, call) {
  source(file.path(scripts,"evaluation.R"),local=TRUE)
  x <- panel$benchmark
  te <- x$split$test
  n <- ncol(x$Y)
  obs <- as.vector(x$Y_raw[te,])
  ok <- as.vector(x$quality_mask[te,])
  dest <- competitor_path(out,job)
  out <- file.path(out,"competitors")
  input <- file.path(out,"benchmark-input.rds")
  if (!file.exists(input)) atomic_rds(x,input)
  if (!identical(readRDS(input),x)) stop("Benchmark input changed.")
  hash <- unname(tools::md5sum(input))
  frame <- function(model,mu,lo,hi,lp) {
    stopifnot(all(lengths(list(mu,lo,hi,lp))==length(obs)))
    data.frame(model=model,row=rep(te,n),series=rep(seq_len(n),each=length(te)),
      observed=obs,mean_intensity=c(mu),count_lower=c(lo),count_upper=c(hi),
      level=.95,log_score=c(lp))
  }
  if (job=="pnar") {
    z <- rbind(pnar_calendar(x,1L),pnar_calendar(x,2L))
  } else if (job=="sa_pgss") {
    step(file.path(scripts,"run_pems_sa_pgss.R"),input,
         file.path(scripts,"run_sa_pgss.R"),dest,min(cores,24L),opt$profile)
    sa <- readRDS(file.path(dest,"forecasts.rds"))
    stopifnot(identical(sa$rows,te),sa$input_md5==hash,
              identical(dim(sa$mean),c(length(te),n)),
              all(read.csv(file.path(dest,"selected_hyperparameters.csv"))$series==x$series_labels))
    z <- frame("sa-PGSS",sa$mean,sa$lower,sa$upper,sa$log_score)
  } else {
    if (!nzchar(Sys.which(opt$python))) stop("Supply --python with a Python interpreter that has NumPy, pandas and PyTorch.")
    step(file.path(scripts,"export_pems_baseline_inputs.R"),input,file.path(out,"input"),panel$config$cells)
    call(opt$python,c(file.path(scripts,"fit_pems_gwn.py"),out,job,
                      "--output",dest,"--threads",min(cores,4L),"--schedule",opt$profile))
    meta <- jsonlite::read_json(file.path(dest,"complete.json"),simplifyVector=TRUE)
    path <- file.path(dest,"test_rates.csv.gz")
    rates <- read.csv(gzfile(path),check.names=FALSE)
    stopifnot(meta$input_md5==hash,meta$valid_test_cells==sum(ok),
              meta$forecast_sha256==digest::digest(file=path,algo="sha256"),
              identical(rates$row,te),identical(names(rates)[-1],as.character(x$series_labels)))
    # The neural models supply point forecasts. Apply the PeMS scoring convention.
    mu <- as.vector(as.matrix(rates[-1]))
    z <- frame(meta$method,mu,qpois(.025,mu),qpois(.975,mu),dpois(obs,mu,log=TRUE))
  }
  z$valid <- rep(ok,length.out=nrow(z))
  z$timestamp <- x$time_labels[z$row]
  z$period <- "test"
  stopifnot(all(is.finite(z$mean_intensity)),all(is.finite(z$log_score[z$valid])))
  atomic_csv(z,file.path(dest,"predictions.csv"))
}
