\name{register_tissue}
\alias{register_tissue}
\title{Register a Visium H&E image and tissue footprint}
\usage{
register_tissue(image_path, positions_path, pos,
  scale_path = file.path(dirname(image_path), "scalefactors_json.json"))
}
\arguments{
\item{image_path}{Path to an RGB high-resolution H&E PNG.}
\item{positions_path}{Space Ranger position CSV, headered or headerless.}
\item{pos}{Data frame with numeric x/y columns and spot barcodes as row names.}
\item{scale_path}{Space Ranger scale JSON, or NULL to estimate the scale.}
}
\value{Registered tissue domain and image, matched tissue flags, image scale, and alignment diagnostics.}
\description{Estimate a stain-based footprint, reconcile it with Space Ranger spot positions, and fail if balanced agreement is below 85 percent or an axis-aligned registration is not supported by the spot positions. Inspect the alignment before applying the mask.}
