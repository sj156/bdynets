\name{network_trend}
\alias{network_trend}
\title{Plot time series for network nodes or edges}
\usage{
network_trend(x, unit_ids = x$unit_ids, ..., draw = TRUE, xlab = "Time",
  ylab = paste0(x$measure, " (", x$unit, ")"), ylim = NULL)
}
\arguments{
\item{x}{A bdynets_panel.}
\item{unit_ids}{The node or edge IDs to draw, in the desired order.}
\item{...}{Additional base plot arguments, such as main and axes.}
\item{draw}{Draw the plot when TRUE.}
\item{xlab,ylab}{Axis labels.}
\item{ylim}{Optional y-axis limits.}
}
\value{Invisibly a table with time, unit_id and value for the selected series.}
\description{
Plots measurements from a panel against time. Each selected unit has its
own line, and missing observations leave gaps.
}
