#' Spatial Fingerprint Unary Operator
#'
#' @param Data Data frame containing pathway scores.
#' @param Finpre Column name of the pathway fingerprint.
#' @param Thresh Numeric threshold for |Z| activation.
#' @param Pos Data frame of coordinates (`x`, `y` or `Longitude`, `Latitude`).
#' @param Image Background tissue image (or NULL).
#' @param Title Main title.
#' @param tissue Optional registered domain from \code{tissue_domain()}.
#' @return Combined ggplot alignment object.
#' @export
SFinx_UO <- function(Data, Finpre, Thresh = 1, Pos, Image = NULL,
                     Title = "Unary Analysis", tissue = NULL) {
  input <- operator_data(Data, Pos, Finpre, tissue, Thresh)
  xy <- input$xy
  b <- operator_bounds(xy, tissue)
  xy$Score <- input$data[[Finpre]]
  active <- abs(xy$Score) >= Thresh
  subtitle <- "Moran's I unavailable (constant scores or coincident spots)"
  if (stats::sd(xy$Score) > 0 && !anyDuplicated(xy[c("X", "Y")])) {
    weights <- 1 / as.matrix(stats::dist(xy[c("X", "Y")]))
    diag(weights) <- 0
    moran <- ape::Moran.I(xy$Score, weights)
    subtitle <- sprintf("Moran's I = %.4f (p = %.3g)", moran$observed, moran$p.value)
  }

  scatter <- ggplot2::ggplot(xy, ggplot2::aes(.data$X, .data$Y, color = .data$Score)) +
    operator_frame(b, Image) + ggplot2::geom_point(size = 1.3) +
    ggplot2::scale_color_viridis_c(option = "plasma", name = "Score") +
    ggplot2::labs(title = Title, subtitle = Finpre, x = "Longitude", y = "Latitude") +
    ggplot2::theme_classic()
  density <- operator_density_plot(
    xy[active, , drop = FALSE], b, tissue,
    sprintf("Active-spot density (%.1f%% at |Z| >= %g)", 100 * mean(active), Thresh),
    subtitle
  )
  ggpubr::ggarrange(scatter, density, labels = c("A", "B"), ncol = 2)
}
