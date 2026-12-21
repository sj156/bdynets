# Rscript report.R <run-directory>
# Recompute the paper tables from aligned forecasts. All scoring uses raw counts.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript report.R <run-directory>")
run <- normalizePath(args[1], mustWork = TRUE)
script_arg <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
this_script <- normalizePath(gsub("~+~"," ",script_arg,fixed=TRUE))
source(file.path(dirname(this_script),"../../results.R"))
reports <- file.path(run,"reports")
table_dir <- file.path(reports, "tables")
dir.create(table_dir, recursive=TRUE, showWarnings = FALSE)
write_table <- function(x, file) {
  path <- file.path(table_dir, file)
  temp <- tempfile(tmpdir = table_dir)
  write.csv(x, temp, row.names = FALSE, na = "")
  if (!file.rename(temp, path)) stop("Unable to publish ", path)
}
dates <- format(seq(as.Date("2014-01-01"), as.Date("2015-12-01"), by = "month"))
block_ids <- sprintf("area_%03d", 1:552)
years <- substr(dates, 1, 4)
blocks <- length(block_ids)
draw_models <- c("gls", "adaptive_gls")
draw_files <- setNames(file.path(dirname(fit_path(run,draw_models)), "forecasts.rds"), draw_models)
gls <- lapply(draw_files, readRDS)
pnar_file <- file.path(run, "competitors", "pnar", "forecasts.rds")
pnar <- readRDS(pnar_file)
if (!length(pnar) || anyDuplicated(names(pnar)) || any(names(pnar) %in% draw_models)) {
  stop("Invalid set of PNAR forecasts")
}
truth <- gls[[1]]$obs
aligned <- function(z) is.matrix(z) && identical(dim(z), c(24L, 552L)) &&
  identical(rownames(z), dates) && identical(colnames(z), block_ids)
stopifnot(aligned(truth), all(is.finite(truth)), all(truth == floor(truth)), all(truth >= 0),
          sum(truth[years=="2014", ]) == 5385, sum(truth[years=="2015", ]) == 5359)
for (model in names(gls)) {
  x <- gls[[model]]
  stopifnot(identical(as.character(x$dates), dates), aligned(x$obs), all(x$obs == truth),
            length(x$means) >= 2L, length(x$means)==x$manifest$config$n_chains,
            identical(x$model, model), identical(x$model, x$manifest$model),
            identical(x$blocks, block_ids),
            identical(x$manifest$config, gls[[1]]$manifest$config),
            identical(x$manifest$hashes, gls[[1]]$manifest$hashes),
            identical(x$forecast_hash, gls[[1]]$forecast_hash),
            identical(as.character(x$training), format(seq(as.Date("2011-01-01"), by = "month", length.out=36L))),
            x$network_reconstruction < 1e-7)
}
normalize_pnar <- function(x) {
  # The PNAR implementation supplies marginal Poisson forecasts. A joint
  # predictive distribution across blocks would be needed for total intervals.
  stopifnot(aligned(x$mean), aligned(x$logprob), aligned(x$lower), aligned(x$upper))
  lp <- dpois(truth, x$mean, log = TRUE)
  stopifnot(isTRUE(all.equal(as.numeric(x$logprob), as.numeric(lp), tolerance = 1e-10)))
  list(m = x$mean, lp = x$logprob, lo = x$lower, hi = x$upper)
}
forecasts <- c(gls, lapply(pnar, normalize_pnar))
for (obj in forecasts) {
  stopifnot(all(vapply(obj[c("m","lp","lo","hi")], aligned, logical(1))),
            all(is.finite(obj$m) & obj$m >= 0), all(!is.na(obj$lp) & obj$lp <= 1e-10),
            all(is.finite(obj$lo)), all(is.finite(obj$hi)),
            all(obj$lo >= 0 & obj$hi >= obj$lo))
}
root_mean_square <- function(z) {
  scale <- max(abs(z))
  if (scale == 0) return(0)
  scale * sqrt(mean((z / scale)^2))
}
monthly_scores <- function(x, model) {
  error <- x$m - truth
  total <- rowSums(truth)
  bounds <- x$tq
  if (is.null(bounds)) bounds <- matrix(NA_real_, 2, nrow(truth))
  else stopifnot(identical(dim(bounds), c(2L, 24L)), all(is.finite(bounds)), all(bounds[1, ] <= bounds[2, ]))
  data.frame(model, date = dates, year = years, observed = total, predicted = rowSums(x$m),
    RMSE = apply(error, 1, root_mean_square), MAE = rowMeans(abs(error)), NLPD = -rowMeans(x$lp),
    coverage = rowMeans(truth >= x$lo & truth <= x$hi), interval_width = rowMeans(x$hi - x$lo),
    total_lower = bounds[1, ], total_upper = bounds[2, ],
    total_covered = total >= bounds[1, ] & total <= bounds[2, ], row.names = NULL)
}
monthly <- do.call(rbind, Map(monthly_scores, forecasts, names(forecasts)))
annual <- do.call(rbind, lapply(split(monthly, list(monthly$model, monthly$year), drop = TRUE), function(h) {
  stopifnot(nrow(h) == 12, length(unique(h$date)) == 12)
  i <- match(h$date, dates)
  model <- h$model[1]
  x <- forecasts[[model]]
  persistent <- colMeans(x$m[i, ,drop=FALSE] - truth[i, ,drop=FALSE])
  within <- sweep(x$m[i, ,drop=FALSE] - truth[i, ,drop=FALSE], 2, persistent)
  rmse <- root_mean_square(h$RMSE)
  between <- root_mean_square(persistent)
  within <- root_mean_square(within)
  # Check the error decomposition and a direct score on all block-months.
  stopifnot(isTRUE(all.equal(rmse, root_mean_square(x$m[i, ] - truth[i, ]), tolerance=1e-10)),
            isTRUE(all.equal(rmse, root_mean_square(c(between, within)) * sqrt(2), tolerance=1e-10)))
  obs <- sum(h$observed)
  prediction <- sum(h$predicted)
  data.frame(model, year = h$year[1], cells = nrow(h)*blocks,
    RMSE = rmse, MAE = mean(h$MAE), NLPD = mean(h$NLPD),
    block_mean_RMSE = between, within_block_RMSE = within,
    predicted = prediction, observed = obs, total_bias_pct = 100*(prediction/obs - 1),
    coverage95 = mean(h$coverage), interval_width95 = mean(h$interval_width),
    total_covered_months = if (anyNA(h$total_covered)) NA_integer_ else sum(h$total_covered),
    total_interval_width95 = if (anyNA(h$total_covered)) NA_real_ else mean(h$total_upper - h$total_lower))
}))
annual <- annual[order(annual$year, match(annual$model, names(forecasts))), ]
write_table(monthly, "monthly.csv")
write_table(annual, "annual.csv")

# Select the comparison using validation RMSE. The sort provides a reproducible tie break.
candidates_file <- file.path(run, "competitors", "pnar", "candidates.csv")
selection_file <- file.path(run, "competitors", "pnar", "selection.csv")
candidates <- read.csv(candidates_file, stringsAsFactors=FALSE)
selection <- read.csv(selection_file, stringsAsFactors=FALSE)
stopifnot(!anyDuplicated(candidates$model), all(names(pnar) %in% candidates$model))
validation <- annual[annual$year == "2014" & annual$model %in% names(pnar), ]
validation$family <- candidates$family[match(validation$model, candidates$model)]
champions <- do.call(rbind, lapply(c("standard","history"), function(family) {
  eligible <- validation[validation$family == family, ]
  chosen <- selection[selection$family == family & selection$criterion == "RMSE", ]
  stopifnot(nrow(eligible)>0L, nrow(chosen)==1L, chosen$model %in% eligible$model)
  val <- eligible$RMSE[match(chosen$model, eligible$model)]
  stopifnot(isTRUE(all.equal(val, min(eligible$RMSE), tolerance=1e-10)),
            isTRUE(all.equal(val, chosen$validation_value, tolerance=1e-10)))
  data.frame(family, method=chosen$model, year=2014, criterion="RMSE", value=val)
}))
reference <- champions$method[champions$family == "standard"]
history_reference <- champions$method[champions$family == "history"]
write_table(champions, "reference.csv")
set.seed(20261212L)
# Each replicate draws four complete 3-month stretches with circular wrapping.
# All 552 blocks in each selected month remain together.
bootstrap <- replicate(10000L,
  as.vector(outer(0:2, sample.int(12L, 4L, replace = TRUE), "+") - 1L) %% 12L + 1L)
resample_loss <- function(v, metric) {
  if (metric == "RMSE") {
    peak <- max(v)
    if (peak == 0) return(rep(0, ncol(bootstrap)))
    return(peak * sqrt(colMeans(matrix((v[bootstrap]/peak)^2, nrow = 12L))))
  }
  colMeans(matrix(v[bootstrap], nrow = 12L))
}
paired_loss <- function(model, ref, y) {
  left <- monthly[monthly$model == model & monthly$year == y, ]
  right <- monthly[monthly$model == ref & monthly$year == y, ]
  stopifnot(identical(left$date, right$date))
  do.call(rbind, lapply(c("RMSE", "MAE", "NLPD"), function(metric) {
    u <- left[[metric]]
    v <- right[[metric]]
    aggregate_loss <- if (metric == "RMSE") root_mean_square else mean
    delta <- resample_loss(u, metric) - resample_loss(v, metric)
    interval <- if (all(is.finite(delta))) quantile(delta, c(.025, .975), names=FALSE) else rep(NA_real_, 2)
    data.frame(model, reference = ref, year = y, metric,
      difference = aggregate_loss(u) - aggregate_loss(v), low95 = interval[1],
      high95 = interval[2], months_won = sum(u < v), months_tied = sum(u == v))
  }))
}
contrasts <- rbind(data.frame(model = draw_models, reference),
                   data.frame(model = draw_models, reference = history_reference),
                   data.frame(model = "adaptive_gls", reference = "gls"))
paired <- do.call(rbind, lapply(c("2014", "2015"), function(y) {
  do.call(rbind, Map(paired_loss, contrasts$model, contrasts$reference, MoreArgs=list(y = y)))
}))
write_table(paired, "paired.csv")

diagnostics <- do.call(rbind, lapply(draw_models, function(model) {
  d <- gls[[model]]$diag
  stopifnot(all(c("what","rhat","ess","ess_tail") %in% names(d)), nrow(d) >= 3L,
    !anyNA(d$what), !anyDuplicated(d$what))
  d$model <- model
  d
}) |> lapply(function(d) d[,c("model","what","rhat","ess","ess_tail")]))
write_table(diagnostics, "diagnostics.csv")
computing <- do.call(rbind, lapply(gls, function(x) {
  cfg <- x$manifest$config
  data.frame(model = x$model, chains = cfg$n_chains, iterations = cfg$n_iter,
    warmup = cfg$burn_mcmc, thin = cfg$thin,
    predictive_draws = x$draws, seed = x$seed, seconds_fit = x$elapsed,
    intensity_floor_2014 = x$clips["2014","lower"], intensity_floor_2015 = x$clips["2015","lower"],
    intensity_ceiling_2014 = x$clips["2014","upper"], intensity_ceiling_2015 = x$clips["2015","upper"])
}))
write_table(computing, "computation.csv")
chain_scores <- do.call(rbind, lapply(draw_models, function(model) {
  x <- gls[[model]]
  stopifnot(isTRUE(all.equal(as.vector(Reduce("+", x$means)/length(x$means)),
                             as.vector(x$m), tolerance=1e-9)))
  do.call(rbind, lapply(seq_along(x$means), function(chain) {
    mu <- x$means[[chain]]
    stopifnot(identical(dim(mu), dim(truth)), all(is.finite(mu)))
    do.call(rbind, lapply(unique(years), function(year) {
      i <- years == year
      data.frame(model, chain, year, RMSE = root_mean_square(mu[i, ] - truth[i, ]),
                 MAE = mean(abs(mu[i, ] - truth[i, ])), total = sum(mu[i, ]))
    }))
  }))
}))
write_table(chain_scores, "chain-scores.csv")
labels <- c(gls="Vanilla GLS", adaptive_gls="Adaptive GLS")
method_label <- function(model) ifelse(model %in% names(labels), labels[model], model)
test <- annual[annual$year == "2015", ]
manuscript <- data.frame(Method = method_label(test$model),
  RMSE = test$RMSE, MAE = test$MAE, NLPD = test$NLPD, Coverage = test$coverage95,
  'Forecast total' = round(test$predicted), 'Total error (%)' = test$total_bias_pct,
  check.names = FALSE)
score_path <- file.path(run,"competitors","scores.csv")
details <- file.path(run,"competitors","neural","scores.csv")
competitor_scores <- read.csv(score_path)
remaining <- competitor_scores[!competitor_scores$model %in% names(pnar),]
totals <- aggregate(total~model,read.csv(details),mean)
totals <- rbind(totals,read.csv(file.path(run,"competitors","sa_pgss","scores.csv"))[c("model","total")])
remaining$total <- totals$total[match(remaining$model,totals$model)]
remaining$actual <- unique(test$observed)
remaining$coverage <- remaining$coverage95
stopifnot(setequal(remaining$model,c("sa-PGSS","Graph WaveNet","STGCN")))
more <- data.frame(Method=remaining$model, RMSE=remaining$RMSE, MAE=remaining$MAE,
  NLPD=remaining$NLPD, Coverage=remaining$coverage, 'Forecast total'=round(remaining$total),
  'Total error (%)'=100*(remaining$total/remaining$actual-1),check.names=FALSE)
manuscript <- rbind(manuscript,more)
paper_table <- manuscript
column_digits <- c(4,4,4,3,0,1)
for (j in seq_along(column_digits)) {
  v <- paper_table[[j+1]]
  paper_table[[j+1]] <- ifelse(abs(v)>=1e5,formatC(v,format="e",digits=2),
                               formatC(v,format="f",digits=column_digits[j]))
}
tmp <- tempfile(tmpdir = table_dir)
writeLines(as.character(knitr::kable(paper_table, format="latex", booktabs=TRUE,
  align=c("l",rep("r",6)), row.names=FALSE)), tmp)
stopifnot(file.rename(tmp, file.path(table_dir, "forecast-table.tex")))
inputs <- c(score_path,details,file.path(run,"competitors","sa_pgss","scores.csv"), draw_files, pnar_file, candidates_file, selection_file, this_script, file.path(dirname(this_script), "Chicago.Rmd"))
write_table(data.frame(file = basename(inputs), sha256 = vapply(inputs, digest::digest,
  character(1), algo="sha256", file=TRUE, serialize=FALSE), row.names = NULL), "report-inputs.csv")
rmarkdown::render(file.path(dirname(this_script), "Chicago.Rmd"), output_file="Chicago.html",
  output_dir=reports, envir=environment(), quiet=TRUE, encoding="UTF-8", intermediates_dir=tempdir())
cat("Forecasts for", nrow(manuscript), "methods.", reference, "and", history_reference, "selected on 2014 RMSE.\n")
print(manuscript, digits=5, row.names=FALSE)
