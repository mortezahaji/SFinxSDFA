\name{tissue_domain}
\alias{tissue_domain}
\title{Define a registered tissue domain}
\usage{tissue_domain(mask, bounds)}
\arguments{
\item{mask}{Logical matrix with tissue coded as \code{TRUE}. Row 1 is the top of the raster.}
\item{bounds}{Numeric vector of outer raster edges: xmin, xmax, ymin, ymax, in spot coordinates.}
}
\value{A domain to pass to SFinx operators and spatial regression.}
\description{Define the tissue footprint used to filter spots and clip analysis grids.}
