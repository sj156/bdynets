\name{gls_count_mixture_forecast}
\alias{gls_count_mixture_forecast}
\title{Forecast counts from posterior draws}
\usage{
gls_count_mixture_forecast(lambda, observed, nb_size = NULL, draws = NULL, seed = NULL)
}
\arguments{
\item{lambda}{Time by series by draw array of intensities.}
\item{observed}{Time by series count matrix.}
\item{nb_size}{One positive negative binomial size per posterior draw. NULL uses Poisson.}
\item{draws}{Optional predictive draws for empirical Poisson intervals.}
\item{seed}{Optional seed for drawing Poisson counts.}
}
\description{Pair each intensity draw with its sampled size for mixture log scores and 95 percent equal-tailed prediction intervals.}
\value{Matrices named mean, logprob, lower and upper.}
