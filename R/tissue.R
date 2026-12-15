#' Define a registered tissue domain
#'
#' @param mask Logical matrix with TRUE for tissue and a top-left origin.
#' @param bounds Outer raster edges in spatial units: xmin, xmax, ymin, ymax.
#' @return A tissue domain for the SFinx and SDFA functions.
#' @export
tissue_domain <- function(mask, bounds) {
  if (!is.matrix(mask) || !is.logical(mask) || !length(mask) ||
      anyNA(mask) || !any(mask)) stop("mask must be a nonempty logical matrix with tissue cells.")
  if (!is.numeric(bounds) || length(bounds) != 4L || any(!is.finite(bounds)) ||
      bounds[1] >= bounds[2] || bounds[3] >= bounds[4]) {
    stop("bounds must be finite xmin, xmax, ymin, ymax, with positive spans.")
  }
  list(mask = mask, bounds = as.numeric(bounds))
}

in_tissue <- function(x, y, tissue) {
  if (is.null(tissue)) return(is.finite(x) & is.finite(y))
  b <- tissue$bounds
  u <- (x - b[1]) / (b[2] - b[1])
  v <- (b[4] - y) / (b[4] - b[3])
  inside <- is.finite(u) & is.finite(v) & u >= 0 & u <= 1 & v >= 0 & v <= 1
  keep <- rep(FALSE, length(x))
  nr <- nrow(tissue$mask)
  nc <- ncol(tissue$mask)
  row <- pmin(nr, floor(v[inside] * nr) + 1L)
  col <- pmin(nc, floor(u[inside] * nc) + 1L)
  keep[inside] <- tissue$mask[cbind(row, col)]
  keep
}

operator_data <- function(Data, Pos, columns, tissue, threshold) {
  if (!is.numeric(threshold) || length(threshold) != 1L ||
      !is.finite(threshold) || threshold < 0) stop("Thresh must be nonnegative and finite.")
  if (nrow(Data) != nrow(Pos) || !all(columns %in% names(Data)) ||
      !all(vapply(Data[columns], is.numeric, logical(1)))) {
    stop("Supply numeric scores and one corresponding coordinate row per spot.")
  }
  axes <- if (all(c("Longitude", "Latitude") %in% names(Pos))) {
    c("Longitude", "Latitude")
  } else c("x", "y")
  if (!all(axes %in% names(Pos))) stop("Pos must contain x/y or Longitude/Latitude.")
  xy <- data.frame(X = Pos[[axes[1]]], Y = Pos[[axes[2]]])
  if (!all(vapply(xy, is.numeric, logical(1)))) stop("Coordinates must be numeric.")
  keep <- in_tissue(xy$X, xy$Y, tissue)
  for (column in columns) keep <- keep & is.finite(Data[[column]])
  if (sum(keep) < 3L) stop("At least three finite in-domain spots are required.")
  list(data = Data[keep, , drop = FALSE], xy = xy[keep, , drop = FALSE])
}

operator_bounds <- function(xy, tissue) {
  b <- if (!is.null(tissue)) tissue$bounds else c(range(xy$X), range(xy$Y))
  if (b[1] == b[2] || b[3] == b[4]) stop("Both coordinate axes must span a nonzero range.")
  b
}

operator_frame <- function(b, Image = NULL) {
  list(if (!is.null(Image)) {
    ggplot2::annotation_raster(grDevices::as.raster(Image), b[1], b[2], b[3], b[4])
  }, ggplot2::coord_fixed(xlim = b[1:2], ylim = b[3:4], expand = FALSE))
}

operator_density <- function(points, b, tissue, n = 100L) {
  xy <- expand.grid(X = seq(b[1], b[2], length.out = n),
                    Y = seq(b[3], b[4], length.out = n))
  xy$density <- NA_real_
  if (length(unique(points$X)) >= 2L && length(unique(points$Y)) >= 2L) {
    bandwidth <- vapply(points[c("X", "Y")], MASS::bandwidth.nrd, numeric(1))
    if (all(is.finite(bandwidth) & bandwidth > 0)) {
      surface <- MASS::kde2d(points$X, points$Y, h = bandwidth, n = n, lims = b)
      keep <- in_tissue(xy$X, xy$Y, tissue)
      xy$density[keep] <- as.vector(surface$z)[keep]
    }
  }
  xy
}

operator_density_plot <- function(points, b, tissue, title, subtitle = NULL) {
  raster <- operator_density(points, b, tissue)
  ggplot2::ggplot(raster, ggplot2::aes(x = .data$X, y = .data$Y, fill = .data$density)) +
    ggplot2::geom_raster(na.rm = TRUE) + operator_frame(b) +
    ggplot2::scale_fill_viridis_c(option = "plasma", na.value = "transparent") +
    ggplot2::labs(title = title, subtitle = subtitle, x = "Longitude", y = "Latitude", fill = "Density") +
    ggplot2::theme_classic() + ggplot2::theme(legend.position = "none")
}

#' Identify points inside a registered tissue domain
#' @param x,y Equal-length numeric coordinate vectors.
#' @param tissue A registered domain.
#' @return A logical vector, FALSE outside tissue.
#' @export
tissue_contains <- function(x, y, tissue) {
  if (!is.numeric(x) || !is.numeric(y) || length(x) != length(y)) {
    stop("x and y must be equal-length numeric vectors.")
  }
  in_tissue(x, y, tissue)
}
