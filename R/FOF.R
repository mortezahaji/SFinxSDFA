#' Spatial Function-on-Function Regression (SDFA)
#'
#' @param Data Data frame containing predictor, response, Longitude, and Latitude.
#' @param Response Name of the response variable column.
#' @param Predictor Name of the predictor variable column.
#' @param k Basis dimension per axis (default 20); reduce for smaller datasets.
#' @param grid_n Resolution of 2D surface evaluation grid.
#' @param tissue Optional registered domain from \code{tissue_domain()}.
#' @return Fitted model, coordinates, coefficient and pointwise CI matrices,
#'   significance mask and domain mask. Matrix rows are longitude, columns are
#'   latitude. Cells outside the tissue domain are NA.
#' @export
FOF_fit <- function(Data, Response, Predictor, k = 20, grid_n = 50, tissue = NULL) {
  cols <- c("Longitude", "Latitude", Response, Predictor)
  if (length(cols) != 4L || anyDuplicated(cols) || !all(cols %in% names(Data)) ||
      !all(vapply(Data[cols], is.numeric, logical(1)))) {
    stop("Supply distinct numeric response, predictor, Longitude and Latitude columns.")
  }
  if (length(k) != 1L || !is.finite(k) || k < 4 || k != floor(k) ||
      length(grid_n) != 1L || !is.finite(grid_n) || grid_n < 2 || grid_n != floor(grid_n)) {
    stop("k must be an integer >= 4; grid_n must be an integer >= 2.")
  }
  keep <- in_tissue(Data$Longitude, Data$Latitude, tissue) &
    is.finite(Data[[Response]]) & is.finite(Data[[Predictor]])
  input <- Data[keep, cols, drop = FALSE]
  if (nrow(input) < 2 * k^2) {
    stop("Too few in-domain observations for this basis size; reduce k.")
  }
  # Construct the formula from names rather than interpolating executable text.
  x <- as.name("Longitude")
  y <- as.name("Latitude")
  baseline <- call("te", x, y, bs = "ps", k = k)
  slope <- call("te", x, y, by = as.name(Predictor), bs = "ps", k = k)
  formula <- stats::as.formula(call("~", as.name(Response), call("+", baseline, slope)))
  model <- mgcv::bam(formula, data = input, method = "REML")

  b <- operator_bounds(data.frame(X = input$Longitude, Y = input$Latitude), tissue)
  lon <- seq(b[1], b[2], length.out = grid_n)
  lat <- seq(b[3], b[4], length.out = grid_n)
  grid <- expand.grid(Longitude = lon, Latitude = lat)
  grid[[Predictor]] <- 1
  inside <- in_tissue(grid$Longitude, grid$Latitude, tissue)
  if (!any(inside)) stop("No prediction cells fall inside tissue; increase grid_n.")
  pr <- stats::predict(model, grid[inside, , drop = FALSE], type = "terms", se.fit = TRUE)
  by_term <- which(vapply(model$smooth, function(s) identical(s$by, Predictor), logical(1)))
  if (length(by_term) != 1L) stop("Could not identify the spatially varying predictor term.")
  label <- model$smooth[[by_term]]$label
  beta <- se <- rep(NA_real_, nrow(grid))
  beta[inside] <- pr$fit[, label]
  se[inside] <- pr$se.fit[, label]
  lower <- beta - 1.96 * se
  upper <- beta + 1.96 * se
  as_surface <- function(x) matrix(x, nrow = grid_n, ncol = grid_n)
  list(model = model, longitude = lon, latitude = lat,
       beta_surface = as_surface(beta), lower_ci = as_surface(lower),
       upper_ci = as_surface(upper), significance_mask = as_surface(as.numeric(lower > 0 | upper < 0)),
       domain_mask = as_surface(inside))
}
