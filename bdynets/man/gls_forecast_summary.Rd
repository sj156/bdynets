\name{gls_forecast_summary}
\alias{gls_forecast_summary}
\title{Compact posterior predictive count summaries}
\usage{
gls_forecast_summary(prediction, Y, level = 0.95, quantile_type = 1L)
}
\arguments{
\item{prediction}{A GLS prediction containing intensity and count draws, forecast rows, and a label.}
\item{Y}{Full observed time-by-series count matrix.}
\item{quantile_type}{Quantile convention for empirical Poisson intervals. NB intervals use integer quantiles of the mixture CDF.}
\item{level}{Central predictive interval probability.}
}
\description{Aggregates forecast draws to pointwise predictive means, count intervals and log predictive probabilities.}
\details{For adaptive GLS the point forecast averages the conditional means integrated over the next innovations. When \code{prediction$nb_size} is present, the score and equal-tailed intervals integrate the negative binomial distribution over paired size and intensity draws. Otherwise the score integrates Poisson masses and the intervals use empirical count quantiles.}
\value{One row per forecast time and series, including observed count, mean intensity, interval bounds and log score.}
