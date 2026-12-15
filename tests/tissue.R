library(SFinxSDFA)
domain <- tissue_domain(matrix(c(TRUE, FALSE, FALSE, TRUE), 2L, byrow = TRUE), c(0, 2, 0, 2))
stopifnot(identical(SFinxSDFA:::in_tissue(c(.25, 1.75, -.01, 1.75, NA),
                                        c(1.75, 1.75, 1, .25, 1), domain),
                    c(TRUE, FALSE, FALSE, TRUE, FALSE)))
set.seed(15)
pos <- data.frame(x = runif(200, 0, 2), y = runif(200, 0, 2))
scores <- data.frame(a = rnorm(200), b = rnorm(200))
inactive <- SFinx_BO(scores, "a", "b", 100, pos, tissue = domain)
stopifnot(is.na(inactive$jaccard), all(is.na(inactive$plots$Union$data$density)))
all_active <- SFinx_BO(scores, "a", "b", 0, pos, tissue = domain)
stopifnot(all_active$jaccard == 1)
density <- all_active$plots$Union$data
outside <- !SFinxSDFA:::in_tissue(density$X, density$Y, domain)
stopifnot(all(is.na(density$density[outside])), any(is.finite(density$density[!outside])))
raw <- data.frame(Longitude = pos$x, Latitude = pos$y, scores)
fit <- FOF_fit(raw, "b", "a", k = 4, grid_n = 20, tissue = domain)
stopifnot(stats::nobs(fit$model) == sum(SFinxSDFA:::in_tissue(pos$x, pos$y, domain)),
          all(is.na(fit$beta_surface[!fit$domain_mask])),
          all(is.finite(fit$beta_surface[fit$domain_mask])),
          all(fit$lower_ci[fit$domain_mask] <= fit$beta_surface[fit$domain_mask]),
          all(fit$upper_ci[fit$domain_mask] >= fit$beta_surface[fit$domain_mask]))
unchanged <- rotation_check(fit, angle_deg = 0)
stopifnot(unchanged$summary$matched_locations == sum(fit$domain_mask),
          unchanged$summary$coefficient_rmse < 1e-8)
rotated <- rotation_check(fit)
stopifnot(rotated$summary$matched_locations == nrow(unchanged$locations),
          is.finite(rotated$summary$coefficient_rmse))

# Verify registration with a non-square image, an off-center stain region,
# and known Space Ranger coordinates. No manuscript inputs are needed.
d <- tempfile()
dir.create(d)
png <- file.path(d, "small.png")
img <- array(1, c(64L, 80L, 3L))
img[13:51, 20:54, 1] <- 0.72
img[13:51, 20:54, 2] <- 0.27
img[13:51, 20:54, 3] <- 0.68
png::writePNG(img, png)
xy <- expand.grid(pixel_row = c(6, 22, 38, 46, 59), pixel_col = c(5, 28, 45, 71))
spots <- data.frame(barcode = paste0("spot_", seq_len(nrow(xy))),
                    in_tissue = as.integer(xy$pixel_row >= 12 & xy$pixel_row <= 50 &
                                            xy$pixel_col >= 19 & xy$pixel_col <= 53),
                    array_row = 0L, array_col = 0L, xy)
utils::write.csv(spots, file.path(d, "positions.csv"), row.names = FALSE)
writeLines('{"tissue_hires_scalef": 1}', file.path(d, "scalefactors_json.json"))
pos <- data.frame(x = 2 * xy$pixel_row + 10, y = 3 * xy$pixel_col - 5, row.names = spots$barcode)
registered <- register_tissue(png, file.path(d, "positions.csv"), pos)
stopifnot(registered$balanced_agreement == 1,
          identical(registered$observed_in_tissue, spots$in_tissue == 1),
          identical(tissue_contains(pos$x, pos$y, registered), spots$in_tissue == 1))
unlink(d, recursive = TRUE)

# Exercise ortholog lookup without network access.
cache <- get("ortholog_cache", asNamespace("SFinxSDFA"))
cache$table <- data.frame(Symbol = c("GENE", "Gene"), DB.Class.Key = c(1L, 1L),
                          Common.Organism.Name = c("human", "mouse, laboratory"))
stopifnot(identical(convert_human_to_mouse("GENE"), "Gene"))
