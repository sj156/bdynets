\name{forecast_metrics}
\alias{forecast_metrics}
\alias{poisson_count_forecast}
\alias{score_count_forecast}
\alias{poisson_forecast_metrics}
\title{Score aligned point and probabilistic forecasts}
\usage{
forecast_metrics(observed, predicted, lower = NULL, upper = NULL,
                 log_prob = NULL)
poisson_forecast_metrics(observed, rate, level = 0.95)
poisson_count_forecast(observed, rate, level = 0.95)
score_count_forecast(observed, forecast)
}
\arguments{
\item{forecast}{List with mean, lower, upper and logprob aligned with observed.}
\item{observed}{Finite numeric vector or array, integer counts for Poisson scores.}
\item{predicted, rate}{Aligned point forecasts or nonnegative Poisson rates.}
\item{lower, upper}{Optional aligned predictive bounds. Supply both or neither.}
\item{log_prob}{Optional aligned natural log probabilities of realized observations.}
\item{level}{Central Poisson prediction interval probability.}
}
\description{Weights all cells equally, including zeros. Supply a common evaluation sample with no missing values. A zero predictive probability yields positive infinite loss.}
\value{\code{poisson_count_forecast} returns a list of aligned mean, lower, upper and logprob values. The scoring functions return a named numeric vector of MAE, count or response RMSE, inclusive coverage (fraction), mean interval width and mean negative log probability. Unavailable optional scores are NA.}
\examples{
poisson_forecast_metrics(c(0, 2, 4), c(0.5, 2, 3))
}
