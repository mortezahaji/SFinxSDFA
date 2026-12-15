#' Spatial Fingerprint Binary Operator
#'
#' @param Data Data frame containing both pathway scores.
#' @param Finpre1 Column name of the first pathway fingerprint.
#' @param Finpre2 Column name of the second pathway fingerprint.
#' @param Thresh Numeric threshold for |Z| activation.
#' @param Pos Data frame of coordinates (`x`, `y` or `Longitude`, `Latitude`).
#' @param Image Background tissue image (or NULL).
#' @param Title Main title.
#' @param tissue Optional registered domain from \code{tissue_domain()}.
#' @return List containing individual plots and combined grobs.
#' @export
SFinx_BO <- function(Data, Finpre1, Finpre2, Thresh = 1, Pos, Image = NULL,
                     Title = "Binary Analysis", tissue = NULL) {
  input <- operator_data(Data, Pos, c(Finpre1, Finpre2), tissue, Thresh)
  xy <- input$xy
  b <- operator_bounds(xy, tissue)
  first <- abs(input$data[[Finpre1]])
  second <- abs(input$data[[Finpre2]])
  a <- first >= Thresh
  z <- second >= Thresh
  either <- a | z
  both <- a & z
  jaccard <- if (any(either)) sum(both) / sum(either) else NA_real_
  label <- if (is.na(jaccard)) "undefined" else sprintf("%.3f", jaccard)
  density <- function(keep, title) operator_density_plot(xy[keep, , drop = FALSE], b, tissue, title)
  dominant <- xy[either, , drop = FALSE]
  dominant$Dominant <- factor(ifelse(first[either] > second[either], Finpre1,
                                    ifelse(first[either] < second[either], Finpre2, "Tie")))
  maximum <- ggplot2::ggplot(dominant, ggplot2::aes(.data$X, .data$Y, color = .data$Dominant)) +
    operator_frame(b, Image) + ggplot2::geom_point(size = 1.3) +
    ggplot2::labs(title = "Maximum (dominant fingerprint)", x = "Longitude",
                  y = "Latitude", color = NULL) + ggplot2::theme_classic() +
    ggplot2::theme(legend.position = "bottom")
  plots <- list(SC1 = density(a, Finpre1), SC2 = density(z, Finpre2),
                Union = density(either, "Union"),
                Intersection = density(both, paste0("Intersection (Jaccard = ", label, ")")),
                Difference = density(xor(a, z), "Symmetric difference"), Maximum = maximum)
  combined <- ggpubr::ggarrange(plotlist = plots, labels = LETTERS[1:6], ncol = 2, nrow = 3)
  combined <- ggpubr::annotate_figure(combined, top = ggpubr::text_grob(Title, face = "bold"))
  list(combined = combined, plots = plots, jaccard = jaccard)
}
