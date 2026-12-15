library(SFinxSDFA)
data("synthetic_tissue", package = "SFinxSDFA")
demo <- synthetic_tissue
stopifnot(identical(dim(demo$spots), c(541L, 6L)),
          identical(dim(demo$mask), c(180L, 180L)),
          identical(dim(demo$true_beta), dim(demo$mask)),
          !anyDuplicated(demo$spots$spot_id),
          all(is.na(demo$true_beta[!demo$mask])),
          any(demo$spots$true_beta > 0.6), any(demo$spots$true_beta < -0.6))
tissue <- tissue_domain(demo$mask, demo$bounds)
stopifnot(all(tissue_contains(demo$spots$Longitude, demo$spots$Latitude, tissue)))
# Make sure the measured response is used and the known coefficient is held out.
fit <- FOF_fit(demo$spots, "Lupus_nephritis", "Neutrophil_activation",
               k = 8, grid_n = 40, tissue = tissue)
stopifnot(stats::nobs(fit$model) == nrow(demo$spots),
          !("true_beta" %in% names(stats::model.frame(fit$model))),
          all(is.na(fit$beta_surface[!fit$domain_mask])))
grid <- expand.grid(Longitude = fit$longitude, Latitude = fit$latitude)
i <- pmin(180L, 1L + floor((100 - grid$Latitude) * 1.8))
j <- pmin(180L, 1L + floor(grid$Longitude * 1.8))
truth <- demo$true_beta[cbind(i, j)]
keep <- is.finite(truth) & is.finite(fit$beta_surface)
stopifnot(sum(keep) > 500L, stats::cor(truth[keep], as.vector(fit$beta_surface)[keep]) > .85)
