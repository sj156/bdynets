\name{plot.bdynets_network}
\alias{plot.bdynets_network}
\title{Draw network topology}
\usage{
\method{plot}{bdynets_network}(x, main = "Network", ...,
  layout = c("auto", "kk", "circle"), node_labels = NULL)
}
\arguments{
\item{x}{A bdynets_network.}
\item{main}{Plot title.}
\item{...}{Additional arguments passed to the base plot canvas.}
\item{layout}{Layout method passed to \code{\link{network_layout}}.}
\item{node_labels}{Show node labels. The default labels schematic diagrams
with up to 30 nodes.}
}
\value{Invisibly, the network with its drawing positions.}
\description{Shows the supplied nodes and links. The layout is calculated when needed.}
