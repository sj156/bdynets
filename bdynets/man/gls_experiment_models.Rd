\name{gls_experiment_models}
\alias{gls_pnar_forecast}
\alias{gls_experiment_dss}
\alias{gls_static_forecast}
\title{Static count-network benchmarks and paired GLS projection selection}
\usage{
gls_pnar_forecast(Y, graph, covariates, train_rows, test_rows,
  order = 1L, pooled = FALSE, standardize = FALSE, pre_history = NULL)
gls_experiment_dss(fit, validation_rows, block_length = 8L,
  tolerance = .007, control = fit$control, keep_own = FALSE,
  criterion = c("mean_neg_log_prob", "poisson_deviance"))
gls_static_forecast(Y, X, covariates, pairs, train_rows, test_rows,
  control = gls_control(nb_size_prior = c(median = 200, log_sd = 1.5)),
  checkpoint_dir = NULL, chunk_size = 100L,
  checkpoint_every = 100L, resume = FALSE, cores = 1L, graph = NULL)
}
\arguments{
\item{criterion}{Validation loss for paired one-standard-error selection. The default mixes predictive probabilities across projected posterior draws using the fitted likelihood.}
\item{Y}{Nonnegative integer time-by-series matrix.}
\item{graph}{Graph object with series-aligned adjacency and weight matrices. Required for static regression when learning Graph-Laplace affinity.}
\item{covariates}{Finite matrix with one row per observation time.}
\item{train_rows, test_rows, validation_rows}{Ordered row indices for chronological evaluation.}
\item{order}{One or two temporal lags.}
\item{pooled}{Fit a single coefficient vector shared by all targets.}
\item{standardize}{Center and scale logged lags using the training block.}
\item{pre_history}{Rows of counts preceding the observed series.}
\item{fit}{A fitted general GLS model.}
\item{block_length}{Length of circular validation blocks for standard errors of paired loss differences.}
\item{tolerance}{Allowed relative validation loss increase over the continuous fit for the alternative selection rule.}
\item{keep_own}{Fix the multipliers for all supplied own-history terms at one throughout projection and validation. When enabled, the sparse summary selects cross-site neighbors conditional on own history. The path reports both total retained terms and selected cross-site neighbors.}
\item{control}{A GLS control object.}
\item{checkpoint_dir, chunk_size, checkpoint_every, resume}{Directory, retained samples per chunk, checkpoint interval, and whether to resume a matching static run. A temporary directory is used when omitted.}
\item{cores}{Maximum concurrent chains when parallel chains are enabled.}
\item{X}{Matrix of standardized lagged log counts for static regression.}
\item{pairs}{Candidate dictionary with target, source and positive affinity.}
}
\description{PNAR fits Poisson log-linear regressions with source-network averages and own-history terms. Static Bayesian regression uses a sampled negative binomial size by default with signed persistent coefficients, fixed or learned Graph-Laplace affinities and global-local half-Cauchy shrinkage. For learned affinity, supply the graph and set \code{control$affinity_model = "graph_laplace"}. The same graph score and chi prior as in dynamic GLS are used. The projection selector evaluates all available candidate supports on validation using common random numbers and paired time-block uncertainty.}
\value{PNAR returns test means, log probabilities of the observed test counts, 95 percent count intervals, and coefficients. The static sampler returns test intensity draws, coefficient draws, and chain indices. Learned-affinity fits also return chi draws and the candidate-aligned affinity feature. Projection selection returns multipliers under the paired one-standard-error and relative-tolerance rules plus the scored validation path.}
