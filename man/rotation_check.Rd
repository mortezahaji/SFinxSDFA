\name{rotation_check}
\alias{rotation_check}
\title{Check orientation sensitivity of a fitted coefficient surface}
\usage{rotation_check(fit, angle_deg = 30)}
\arguments{
\item{fit}{Result from \code{FOF_fit()}.}
\item{angle_deg}{Counterclockwise rotation about the fitted spot centroid, in degrees.}
}
\value{A list with summary metrics and paired predictions at the original in-domain locations.}
\description{Rotate the fitted spots and their evaluation grid together, refit the model, and compare coefficient estimates and pointwise intervals at matched locations.}
