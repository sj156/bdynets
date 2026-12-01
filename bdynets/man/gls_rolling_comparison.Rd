\name{gls_rolling_comparison}
\alias{gls_rolling_comparison}
\title{Compare rolling one-step count forecasts on a chronological half split}
\usage{
gls_rolling_comparison(Y, graph, covariates = NULL,
  methods = c("gls", "pooled-pnar", "pnar1", "pnar2", "poisson-lasso",
    "sa-pgss", "stgcn", "graph-wavenet"),
  validation_fraction = 0.2, control = gls_control(), seed = 1L,
  neural_profile = c("full", "smoke"), sa_options = list(),
  lasso_options = list())
}
\arguments{
\item{Y}{Time-by-series nonnegative integer counts, including genuine zeros.}
\item{graph}{A GLS graph in count-column order.}
\item{covariates}{Known numeric time-by-covariate matrix; NULL omits these predictors.}
\item{methods}{Distinct names from the default roster.}
\item{validation_fraction}{Fraction of the first half reserved for validation, rounded down with at least one validation row.}
\item{control}{GLS sampler and predictive settings, including its seed.}
\item{seed}{Seed for sa-PGSS and the neural methods.}
\item{neural_profile}{Full validation-based early stopping or two smoke-test epochs.}
\item{sa_options}{Named additional arguments for \code{gls_sa_pgss}, such as the tuning grid and particle counts.}
\item{lasso_options}{Named additional arguments for \code{gls_poisson_lasso_fit}, such as the penalty grid.}
}
\description{Fits on the initial training block, tunes only on the following validation block, and evaluates every remaining observation after the midpoint. The default split is approximately 40/10/50. The test block receives the extra row when the panel length is odd. At each test origin the observed history is available through the preceding time. GLS assimilates validation observations before testing. Lasso selects a penalty by validation negative log probability. Neural methods require optional R torch and LibTorch and more than twelve training rows. They restore their validation-selected weights before testing.}
\value{A list of chronological row indices (split), a five-metric data frame (metrics), and method-specific forecasts with aligned mean, lower, upper and logprob matrices. Coverage is a fraction. GLS and sa-PGSS use predictive mixtures; other methods use plug-in Poisson distributions. Negative neural point forecasts are clipped to zero.}
\examples{
\dontrun{
source(system.file("examples", "rolling-comparison.R", package = "bdynets"))
}
}
