#' Register a Visium H&E image and tissue footprint to spot coordinates
#' @param image_path Path to an RGB high-resolution H&E PNG.
#' @param positions_path Space Ranger position CSV (headered or headerless).
#' @param pos Data frame with numeric x/y columns and spot barcodes as row names.
#' @param scale_path Space Ranger scale JSON, or NULL to estimate the scale.
#' @return A tissue domain plus registered image, matched Space Ranger flags,
#'   scale, scale source, and balanced agreement.
#' @export
register_tissue <- function(image_path, positions_path, pos,
                            scale_path = file.path(dirname(image_path), "scalefactors_json.json")) {
  if (!is.data.frame(pos) || !all(c("x", "y") %in% names(pos)) ||
      !all(vapply(pos[c("x", "y")], is.numeric, logical(1))) ||
      any(!is.finite(pos$x) | !is.finite(pos$y)) || nrow(pos) < 3L) {
    stop("pos must contain finite numeric x/y spot coordinates and barcode row names.")
  }
  image <- magick::image_rotate(magick::image_read(image_path), -90)
  has_header <- grepl('^"?barcode"?,', readLines(positions_path, n = 1L))
  spots <- utils::read.csv(positions_path, header = has_header,
                    col.names = c("barcode", "in_tissue", "array_row", "array_col",
                                  "pixel_row", "pixel_col"),
                    colClasses = c("character", rep("numeric", 5)))
  if (!nrow(spots) || anyNA(spots$barcode) || anyDuplicated(spots$barcode) ||
      any(!spots$in_tissue %in% c(0, 1)) ||
      !all(is.finite(spots$pixel_row) & is.finite(spots$pixel_col))) {
    stop("Invalid Space Ranger positions: ", positions_path)
  }
  matched <- match(rownames(pos), spots$barcode)
  if (anyNA(matched)) {
    stop(sum(is.na(matched)), " analysis barcodes did not match ", positions_path)
  }

  # H&E stain is predominantly purple/pink. A local majority filter suppresses
  # isolated pixels while preserving larger gaps in the section.
  rgb <- png::readPNG(image_path)
  if (length(dim(rgb)) != 3L || dim(rgb)[3] < 3L) {
    stop("Expected an RGB H&E PNG: ", image_path)
  }
  stained <- rgb[, , 3] - rgb[, , 2] > 12 / 255 & rgb[, , 2] < 195 / 255
  window_sum <- function(values) {
    n <- length(values)
    index <- seq_len(n)
    cs <- c(0, cumsum(values))
    cs[pmin(n, index + 4L) + 1L] - cs[pmax(1L, index - 4L)]
  }
  counts <- apply(apply(stained, 2, window_sum), 1, window_sum)
  mask <- counts >= 32L  # Transpose from the second apply gives the -90-degree orientation.
  mask <- mask[nrow(mask):1L, , drop = FALSE]
  info <- magick::image_info(image)
  stopifnot(all(dim(mask) == c(info$height, info$width)))

  # After counterclockwise rotation, plot x follows full-resolution pixel row
  # and plot y (upward) follows full-resolution pixel column.
  tissue_flag <- spots$in_tissue == 1
  alignment_score <- function(scale) {
    col <- round(spots$pixel_row * scale) + 1L
    row <- nrow(mask) - round(spots$pixel_col * scale)
    if (any(row < 1L | row > nrow(mask) | col < 1L | col > ncol(mask))) return(0)
    if (!any(tissue_flag) || all(tissue_flag)) return(0)
    hit <- mask[cbind(row, col)]
    (mean(hit[tissue_flag]) + mean(!hit[!tissue_flag])) / 2
  }

  if (!is.null(scale_path) && file.exists(scale_path)) {
    scale <- jsonlite::fromJSON(scale_path)$tissue_hires_scalef
    if (length(scale) != 1L || !is.finite(scale) || scale <= 0) {
      stop("Invalid tissue_hires_scalef: ", scale_path)
    }
    scale_source <- "Space Ranger"
  } else {
    positive <- c(max(spots$pixel_row), max(spots$pixel_col))
    max_scale <- min((c(ncol(mask), nrow(mask)) - 1) / positive)
    if (!is.finite(max_scale) || max_scale <= 0) stop("Cannot estimate an image scale.")
    candidates <- seq(max_scale / 1000, max_scale, length.out = 1000)
    scores <- vapply(candidates, alignment_score, numeric(1))
    best <- which(scores == max(scores))
    scale <- candidates[best[ceiling(length(best) / 2)]]
    scale_source <- "estimated from tissue flags"
  }
  agreement <- alignment_score(scale)
  if (agreement < 0.85) {
    stop("Weak H&E/spot agreement for ", image_path,
         ". Verify the matching CSV or provide scalefactors_json.json.")
  }

  x_pixel <- spots$pixel_row[matched] * scale
  y_pixel <- spots$pixel_col[matched] * scale
  expected_spacing <- stats::median(RANN::nn2(cbind(x_pixel, y_pixel), k = 2)$nn.dists[, 2])
  fit_axis <- function(values, pixels) {
    fit <- stats::lm(values ~ pixels)
    cf <- unname(stats::coef(fit))
    error <- if (all(is.finite(cf)) && cf[2] != 0) {
      max(abs(stats::residuals(fit) / cf[2]))
    } else Inf
    list(coef = cf, error = error)
  }
  x_fit <- fit_axis(pos$x, x_pixel)
  y_fit <- fit_axis(pos$y, y_pixel)
  # Some exports store the original image axes in the opposite order.
  swap_x <- fit_axis(pos$x, nrow(mask) - 1 - y_pixel)
  swap_y <- fit_axis(pos$y, ncol(mask) - 1 - x_pixel)
  if (max(swap_x$error, swap_y$error) < max(x_fit$error, y_fit$error)) {
    x_fit <- swap_x
    y_fit <- swap_y
    mask <- t(mask)
    image <- magick::image_flip(magick::image_rotate(image, -90))
  }
  if (!is.finite(expected_spacing) || expected_spacing <= 0 ||
      sqrt(x_fit$error^2 + y_fit$error^2) > 0.25 * expected_spacing) {
    stop("SFinx coordinates do not align with the H&E axes for ", image_path,
         ". Check for an additional spatial transform.")
  }
  x_coef <- x_fit$coef
  y_coef <- y_fit$coef
  xb <- x_coef[1] + x_coef[2] * c(-0.5, ncol(mask) - 0.5)
  yb <- y_coef[1] + y_coef[2] * c(-0.5, nrow(mask) - 0.5)
  if (x_coef[2] < 0) {
    mask <- mask[, ncol(mask):1L, drop = FALSE]
    image <- magick::image_flop(image)
  }
  if (y_coef[2] < 0) {
    mask <- mask[nrow(mask):1L, , drop = FALSE]
    image <- magick::image_flip(image)
  }
  out <- tissue_domain(mask, c(sort(xb), sort(yb)))
  out$image <- image
  out$observed_in_tissue <- tissue_flag[matched]
  out$scale <- scale
  out$scale_source <- scale_source
  out$balanced_agreement <- agreement
  out
}
