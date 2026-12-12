\name{network_layout}
\alias{network_layout}
\title{Prepare node positions for a network diagram}
\usage{
network_layout(x, method = c("auto", "kk", "circle"))
}
\arguments{
\item{x}{A bdynets_network or bdynets_panel.}
\item{method}{\code{"auto"} chooses Kamada–Kawai for graphs of up to 500 nodes
with links and igraph available. A circle is used otherwise. Use \code{"kk"}
to require igraph or \code{"circle"} to use node-ID order on a circle.}
}
\value{An object of the same class with node x/y coordinates.}
\description{
Existing positions are used as supplied. With missing positions, only node
IDs and links determine the diagram layout. The result can be reused at
every time in an observation panel.
}
