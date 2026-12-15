# Regenerate from the repository root: Rscript data-raw/synthetic_tissue.R
# This example is entirely simulated and has no patient or animal inputs.
set.seed(2026)

outline <- function(x, y) {
  u <- (x - 50) * cos(.36) + (y - 50) * sin(.36)
  v <- -(x - 50) * sin(.36) + (y - 50) * cos(.36)
  body <- ((u + 3) / 39)^2 + ((v - 1) / 34)^2 <= 1 |
          ((u - 18) / 27)^2 + ((v + 10) / 24)^2 <= 1
  notch <- ((u - 43) / 23)^2 + ((v - 17) / 18)^2 <= 1
  lumen <- ((u + 10) / 8)^2 + ((v + 8) / 5)^2 <= 1
  body & !notch & !lumen
}
gaussian <- function(x, y, a, b, sx, sy) {
  exp(-.5 * (((x - a) / sx)^2 + ((y - b) / sy)^2))
}
beta_field <- function(x, y) {
  2.05 * gaussian(x, y, 31, 66, 12, 13) -
    1.85 * gaussian(x, y, 71, 43, 11, 12)
}
spot_xy <- do.call(rbind, lapply(seq_along(seq(2, 98, by = 2.6)), function(i) {
  data.frame(Longitude = seq(2, 98, by = 3) + (i %% 2L) * 1.5,
             Latitude = 2 + (i - 1L) * 2.6)
}))
spot_xy <- spot_xy[outline(spot_xy$Longitude, spot_xy$Latitude), , drop = FALSE]
x <- spot_xy$Longitude
y <- spot_xy$Latitude
n <- length(x)
spot_xy$Longitude <- x <- x + runif(n, -.28, .28)
spot_xy$Latitude <- y <- y + runif(n, -.28, .28)

# Pixel centers in spot units; raster rows start at the top of the tissue.
p <- (seq_len(180L) - 0.5) * 100 / 180L
gx <- matrix(rep(p, each = 180L), nrow = 180L)
gy <- matrix(rep(rev(p), 180L), nrow = 180L)
mask <- outline(gx, gy)
bounds <- c(0, 100, 0, 100)
mask_contains <- function(x, y) {
  i <- pmin(180L, 1L + floor((100 - y) * 1.8))
  j <- pmin(180L, 1L + floor(x * 1.8))
  mask[cbind(i, j)]
}
keep <- mask_contains(x, y)
spot_xy <- spot_xy[keep, , drop = FALSE]
x <- x[keep]
y <- y[keep]
n <- length(x)
warm <- gaussian(x, y, 30, 66, 10, 12)
cool <- gaussian(x, y, 70, 42, 11, 12)
upper_ridge <- gaussian(x, y, 47, 74, 19, 5)
predictor <- drop(scale(1.6 * warm + 1.55 * cool - 1.20 * upper_ridge +
                        .40 * sin(x / 8 + y / 14) + rnorm(n, sd = .55)))
raw_response <- .65 * gaussian(x, y, 48, 32, 15, 11) +
  beta_field(x, y) * predictor + rnorm(n, sd = .26)
response_sd <- stats::sd(raw_response)
response <- drop(scale(raw_response))
spots <- data.frame(
  spot_id = sprintf("spot_%04d", seq_len(n)),
  spot_xy,
  Neutrophil_activation = predictor,
  Lupus_nephritis = response,
  true_beta = beta_field(x, y) / response_sd,
  row.names = NULL
)
true_beta <- beta_field(gx, gy) / response_sd
true_beta[!mask] <- NA_real_
synthetic_tissue <- list(spots = spots, mask = mask, bounds = bounds,
                         true_beta = true_beta, seed = 2026L)
dir.create("data", showWarnings = FALSE)
save(synthetic_tissue, file = "data/synthetic_tissue.rda", compress = "xz", version = 2)
cat(sprintf("%d spots, %d columns, %d x %d mask.\n", n, ncol(spots), nrow(mask), ncol(mask)))
