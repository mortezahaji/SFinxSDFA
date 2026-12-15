\name{tissue_contains}
\alias{tissue_contains}
\title{Identify points inside a registered tissue domain}
\usage{tissue_contains(x, y, tissue)}
\arguments{
\item{x,y}{Equal-length numeric coordinate vectors.}
\item{tissue}{A registered tissue domain.}
}
\value{A logical vector, FALSE for points outside the domain.}
\description{Query a tissue mask in the spot coordinate system.}
