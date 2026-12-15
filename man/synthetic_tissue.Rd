\name{synthetic_tissue}
\alias{synthetic_tissue}
\title{Synthetic spatial pathway activity in one tissue section}
\description{
A simulated tissue section with an irregular boundary, an interior gap, and
positive and negative zones in the local association between two pathway scores.
No empirical tissue or expression data are used.
}
\usage{data(synthetic_tissue)}
\format{
A list with the following components:
\describe{
  \item{\code{spots}}{A 541 by 6 data frame. Each row is a simulated spot.
    \code{spot_id} is a unique identifier. \code{Longitude} and \code{Latitude}
    are x and y positions in simulated units, not geographic coordinates.
    \code{Neutrophil_activation} and \code{Lupus_nephritis} are standardized
    synthetic predictor and response scores. \code{true_beta} is the known
    coefficient on the standardized response scale at that spot.}
  \item{\code{mask}}{A 180 by 180 logical raster. TRUE marks simulated tissue;
    rows run from top to bottom.}
  \item{\code{bounds}}{Four raster edges: xmin, xmax, ymin, ymax.}
  \item{\code{true_beta}}{A 180 by 180 matrix of known coefficients with the
    same row and column orientation as \code{mask}. Off-tissue pixels are NA.}
  \item{\code{seed}}{The random seed used to generate the example.}
}
}
\details{
The response is simulated from a smooth baseline, a location-specific slope
multiplying the predictor, and independent noise, then centered and scaled.
The known slopes are rescaled to match. The known coefficient is not a model input.
}
