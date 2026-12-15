# Run from the repository root: Rscript examples/run_example.R [output-directory]
# These are simulated scores, not the manuscript's mouse-kidney data.
library(SFinxSDFA)
if (!requireNamespace("plot3D", quietly = TRUE)) {
  stop('Install plot3D to render the example: install.packages("plot3D")')
}
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[[1L]] else "images"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Load the installed package dataset; this example fits only the two score columns.
data("synthetic_tissue", package = "SFinxSDFA")
spots <- synthetic_tissue$spots
pos <- spots[c("Longitude", "Latitude")]
scores <- spots[c("Neutrophil_activation", "Lupus_nephritis")]
tissue <- tissue_domain(synthetic_tissue$mask, synthetic_tissue$bounds)

unary <- SFinx_UO(scores, "Neutrophil_activation", Pos = pos,
                  Title = "Neutrophil activation fingerprint", tissue = tissue)
binary <- SFinx_BO(scores, "Neutrophil_activation", "Lupus_nephritis", Pos = pos,
                   Title = "Synthetic fingerprint operators", tissue = tissue)
fit <- FOF_fit(cbind(pos, scores), Response = "Lupus_nephritis",
               Predictor = "Neutrophil_activation", k = 8, grid_n = 65,
               tissue = tissue)

stopifnot(stats::nobs(fit$model) == nrow(spots), any(!fit$domain_mask), all(is.finite(fit$beta_surface[fit$domain_mask])),
          all(is.na(fit$beta_surface[!fit$domain_mask])))
ggplot2::ggsave(file.path(out, "Unary_Operator_Plot.png"), unary,
                width = 10, height = 4.7, dpi = 150, bg = "white")
ggplot2::ggsave(file.path(out, "Binary_Operators_Plot.png"), binary$combined,
                width = 8.6, height = 11, dpi = 150, bg = "white")

# Use one continuous, symmetric coefficient scale for the estimate and bounds.
surfaces <- list("Lower 95% bound" = fit$lower_ci,
                 "Coefficient estimate" = fit$beta_surface,
                 "Upper 95% bound" = fit$upper_ci)
limit <- max(abs(unlist(surfaces)), abs(synthetic_tissue$true_beta), na.rm = TRUE)
if (limit == 0) limit <- 1
clim <- c(-limit, limit)
palette <- grDevices::colorRampPalette(c("#503380", "#147ea6", "#b8bdc4", "#f5ae38", "#a23221"),
                                      space = "Lab")(256)
make_map <- function(lon, lat, z, label, raster_order = FALSE) {
  cells <- expand.grid(Longitude = lon, Latitude = lat)
  cells$value <- as.vector(if (raster_order) t(z) else z)
  ggplot2::ggplot(cells, ggplot2::aes(Longitude, Latitude, fill = value)) +
    ggplot2::geom_raster() +
    ggplot2::coord_fixed(xlim = c(0, 100), ylim = c(0, 100), expand = FALSE) +
    ggplot2::scale_fill_gradientn(colours = palette, limits = clim,
                                  na.value = "transparent", name = "Coefficient") +
    ggplot2::labs(title = label) + ggplot2::theme_classic() +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12))
}
maps <- lapply(names(surfaces), function(label) {
  make_map(fit$longitude, fit$latitude, surfaces[[label]], label)
})

panels <- ggpubr::ggarrange(plotlist = maps, nrow = 1L, ncol = 3L, common.legend = TRUE,
                           legend = "right")
ggplot2::ggsave(file.path(out, "2D_Coefficient_Maps.png"), panels,
                width = 12, height = 4.1, dpi = 150, bg = "white")

# Compare the fitted surface to the coefficient used to simulate the scores.
n_rows <- nrow(synthetic_tissue$mask)
n_cols <- ncol(synthetic_tissue$mask)
x_pixels <- (seq_len(n_cols) - .5) * 100 / n_cols
y_pixels <- rev((seq_len(n_rows) - .5) * 100 / n_rows)
grid <- expand.grid(Longitude = fit$longitude, Latitude = fit$latitude)
i <- pmax(1L, pmin(n_rows, 1L + floor((100 - grid$Latitude) / 100 * n_rows)))
j <- pmax(1L, pmin(n_cols, 1L + floor(grid$Longitude / 100 * n_cols)))
truth <- synthetic_tissue$true_beta[cbind(i, j)]
pair <- is.finite(truth) & is.finite(fit$beta_surface)
estimate <- as.vector(fit$beta_surface)[pair]
truth <- truth[pair]
comparison <- ggpubr::ggarrange(
  make_map(x_pixels, y_pixels, synthetic_tissue$true_beta, "Simulated coefficient", raster_order = TRUE),
  make_map(fit$longitude, fit$latitude, fit$beta_surface, "Fitted coefficient"),
  ncol = 2L, labels = c("A", "B"), common.legend = TRUE, legend = "right"
)
ggplot2::ggsave(file.path(out, "Coefficient_Recovery.png"), comparison,
                width = 9.5, height = 4.5, dpi = 150, bg = "white")
cat(sprintf("Coefficient recovery: Pearson r = %.3f; RMSE = %.3f; %d matched in-mask cells.\n",
            stats::cor(truth, estimate), sqrt(mean((truth - estimate)^2)), sum(pair)))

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
            stats::nobs(fit$model), nrow(spots), sum(fit$domain_mask), length(fit$domain_mask),
            binary$jaccard))
