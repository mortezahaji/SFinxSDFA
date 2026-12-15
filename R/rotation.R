#' Check orientation sensitivity of a fitted coefficient surface
#'
#' @param fit Result from \code{FOF_fit()}.
#' @param angle_deg Counterclockwise rotation about the centroid of the fitted spots.
#' @return A list with one summary row and paired predictions at the original
#'   in-domain locations. Confidence intervals are pointwise.
#' @export
rotation_check <- function(fit, angle_deg = 30) {
  if (length(angle_deg) != 1L || !is.numeric(angle_deg) || !is.finite(angle_deg)) {
    stop("angle_deg must be a single finite number.")
  }
  model <- fit$model
  data <- stats::model.frame(model)
  predictor <- model$smooth[[2L]]$by
  stopifnot(all(c("Longitude", "Latitude", predictor) %in% names(data)))
  center_x <- mean(data$Longitude)
  center_y <- mean(data$Latitude)
  angle <- angle_deg * pi / 180
  rotate <- function(df) {
    x <- df$Longitude - center_x
    y <- df$Latitude - center_y
    df$Longitude <- center_x + x * cos(angle) - y * sin(angle)
    df$Latitude <- center_y + x * sin(angle) + y * cos(angle)
    df
  }
  rotated <- mgcv::bam(stats::formula(model), data = rotate(data), method = "REML")
  locations <- expand.grid(Longitude = fit$longitude, Latitude = fit$latitude)
  keep <- is.finite(fit$beta_surface) & is.finite(fit$lower_ci) & is.finite(fit$upper_ci)
  stopifnot(any(keep), length(keep) == nrow(locations))
  locations <- locations[as.vector(keep), , drop = FALSE]
  target <- rotate(locations)
  target[[predictor]] <- 1
  prediction <- stats::predict(rotated, newdata = target, type = "terms", se.fit = TRUE)
  term <- rotated$smooth[[2L]]$label
  locations$beta_0 <- fit$beta_surface[keep]
  locations$beta_rotated <- prediction$fit[, term]
  se <- prediction$se.fit[, term]
  stopifnot(all(is.finite(locations$beta_rotated)), all(is.finite(se)))
  locations$lower_0 <- fit$lower_ci[keep]
  locations$upper_0 <- fit$upper_ci[keep]
  locations$lower_rotated <- locations$beta_rotated - 1.96 * se
  locations$upper_rotated <- locations$beta_rotated + 1.96 * se
  locations$difference <- locations$beta_rotated - locations$beta_0
  classify <- function(lower, upper) ifelse(lower > 0, "Positive",
                                            ifelse(upper < 0, "Negative", "Includes zero"))
  locations$class_0 <- classify(locations$lower_0, locations$upper_0)
  locations$class_rotated <- classify(locations$lower_rotated, locations$upper_rotated)
  a <- locations$class_0 != "Includes zero"
  b <- locations$class_rotated != "Includes zero"
  rank_correlation <- if (length(unique(locations$beta_0)) > 1L &&
                          length(unique(locations$beta_rotated)) > 1L) {
    stats::cor(locations$beta_0, locations$beta_rotated, method = "spearman")
  } else NA_real_
  list(summary = data.frame(rotation_degrees = angle_deg,
                            matched_locations = nrow(locations),
                            coefficient_rmse = sqrt(mean(locations$difference^2)),
                            coefficient_spearman = rank_correlation,
                            percent_ci_excludes_zero_0 = 100 * mean(a),
                            percent_ci_excludes_zero_rotated = 100 * mean(b),
                            significant_region_jaccard = if (any(a | b)) sum(a & b) / sum(a | b) else NA_real_,
                            percent_signed_class_agreement = 100 * mean(locations$class_0 == locations$class_rotated)),
       locations = locations)
}
