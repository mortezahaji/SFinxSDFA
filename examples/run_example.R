# Run from the repository root: Rscript examples/run_example.R [output-directory]
# These are simulated scores, not the manuscript's mouse-kidney data.
library(SFinxSDFA)
if (!requireNamespace("plot3D", quietly = TRUE)) {
  stop('Install plot3D to render the example: install.packages("plot3D")')
}
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[[1L]] else "images"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Keep the original README's seed, sample size, coordinates and score draws.
set.seed(42)
n_spots <- 150L
pos <- data.frame(Longitude = runif(n_spots, 0, 100), Latitude = runif(n_spots, 0, 100))
scores <- data.frame(Neutrophil_activation = rnorm(n_spots, 0, 1.5),
                     Lupus_nephritis = rnorm(n_spots, 0, 1.2))
# A synthetic tissue outline with an interior gap makes clipping visible.
p <- (seq_len(160L) - 0.5) * 100 / 160L
x <- matrix(rep(p, each = 160L), nrow = 160L)
y <- matrix(rep(rev(p), 160L), nrow = 160L)
mask <- ((x - 51) / 48)^2 + ((y - 49) / 46)^2 <= 1 &
  ((x - 65) / 10)^2 + ((y - 52) / 14)^2 > 1
tissue <- tissue_domain(mask, c(0, 100, 0, 100))

unary <- SFinx_UO(scores, "Neutrophil_activation", Pos = pos,
                  Title = "Synthetic neutrophil activation", tissue = tissue)
binary <- SFinx_BO(scores, "Neutrophil_activation", "Lupus_nephritis", Pos = pos,
                   Title = "Synthetic fingerprint operators", tissue = tissue)
fit <- FOF_fit(cbind(pos, scores), Response = "Lupus_nephritis",
               Predictor = "Neutrophil_activation", k = 5, grid_n = 50,
               tissue = tissue)

stopifnot(any(!fit$domain_mask), all(is.finite(fit$beta_surface[fit$domain_mask])),
          all(is.na(fit$beta_surface[!fit$domain_mask])))
ggplot2::ggsave(file.path(out, "Unary_Operator_Plot.png"), unary,
                width = 10, height = 4.7, dpi = 150, bg = "white")
ggplot2::ggsave(file.path(out, "Binary_Operators_Plot.png"), binary$combined,
                width = 8.6, height = 11, dpi = 150, bg = "white")

# Use one continuous, symmetric coefficient scale for the estimate and bounds.
surfaces <- list("Lower 95% bound" = fit$lower_ci,
                 "Coefficient estimate" = fit$beta_surface,
                 "Upper 95% bound" = fit$upper_ci)
limit <- max(abs(unlist(surfaces)), na.rm = TRUE)
if (limit == 0) limit <- 1
clim <- c(-limit, limit)
palette <- grDevices::colorRampPalette(c("#503380", "#147ea6", "#b8bdc4", "#f5ae38", "#a23221"),
                                      space = "Lab")(256)
maps <- lapply(names(surfaces), function(label) {
  cells <- expand.grid(Longitude = fit$longitude, Latitude = fit$latitude)
  cells$value <- as.vector(surfaces[[label]])
  ggplot2::ggplot(cells, ggplot2::aes(Longitude, Latitude, fill = value)) +
    ggplot2::geom_tile(width = diff(fit$longitude)[1L] * 0.9,
                       height = diff(fit$latitude)[1L] * 0.9) +
    ggplot2::coord_fixed() +
    ggplot2::scale_fill_gradientn(colours = palette, limits = clim,
                                  na.value = "transparent", name = "Coefficient") +
    ggplot2::labs(title = label) + ggplot2::theme_classic()
})
panels <- ggpubr::ggarrange(plotlist = maps, nrow = 1L, ncol = 3L, common.legend = TRUE,
                           legend = "right")
ggplot2::ggsave(file.path(out, "2D_Coefficient_Maps.png"), panels,
                width = 12, height = 4.1, dpi = 150, bg = "white")

render_3d <- function() {
  grDevices::png(file.path(out, "3D_Coefficient_Surface.png"), width = 1300, height = 950,
                 res = 145, bg = "white")
  on.exit(grDevices::dev.off())
  graphics::par(mar = c(3, 3, 4, 5))
  plot3D::persp3D(x = fit$longitude, y = fit$latitude, z = fit$beta_surface,
                  col = palette, clim = clim, border = NA, shade = NA, zlim = clim,
                  theta = 225, phi = 30, expand = 0.85, ticktype = "detailed",
                  xlab = "Longitude", ylab = "Latitude", zlab = "Coefficient",
                  main = "Spatial coefficient surface (synthetic example)",
                  colkey = list(length = 0.65, side = 4))
}
render_3d()
cat(sprintf("Fit %d of %d spots; %d of %d prediction cells lie in tissue. Jaccard = %.4f.\n",
            stats::nobs(fit$model), n_spots, sum(fit$domain_mask), length(fit$domain_mask),
            binary$jaccard))
