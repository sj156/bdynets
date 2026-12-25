\name{gls_dss_validation_loss}
\alias{gls_dss_validation_loss}
\alias{gls_dss_one_se}
\title{Validation losses and paired selection of DSS candidates}
\usage{
gls_dss_validation_loss(observed, lambda,
  criterion = c("mean_neg_log_prob", "poisson_deviance"), nb_size = NULL)
gls_dss_one_se(losses, sizes, block = 8L)
}
\arguments{
\item{observed}{Validation time by series count matrix.}
\item{lambda}{Corresponding time by series by posterior draw intensity array.}
\item{criterion}{Negative log predictive probability of the count mixture, or Poisson deviance at its mean.}
\item{nb_size}{Optional vector of negative binomial sizes, one per draw. The default log score uses a Poisson mixture.}
\item{losses}{Matrix of per-time validation losses, one column per candidate.}
\item{sizes}{Number of retained terms in each candidate.}
\item{block}{Circular block length for the standard error of paired differences, capped at half the validation length (minimum one).}
}
\description{Average losses across series at each validation time. The default mixes predictive masses over posterior draws on the log scale. Select the smallest eligible support whose mean loss is within one paired standard error of the empirical minimum. Ties within a size use mean loss and then column order.}
\value{The loss function returns one loss per validation time. The selection function returns selected and minimum-loss indices, mean losses, paired standard errors, eligibility and effective block length.}
