# SFinxSDFA: Spatial Fingerprint Analytics & Spatial Functional Data Analysis

[![R-CMD-check](https://img.shields.io/badge/R--package-SFinxSDFA-blue.svg)](https://github.com/mortezahaji/SFinxSDFA) [![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) [![bioRxiv](https://img.shields.io/badge/bioRxiv-10.64898%2F2026.07.15.738836-red.svg)](https://doi.org/10.64898/2026.07.15.738836)

**`SFinxSDFA`** is an R package for reconstructing continuous molecular landscapes, evaluating spatial pathway operators, and fitting spatially varying regression models on spatial transcriptomics (ST) data.

By combining **Spatial Fingerprint Analytics (SFinx)** and **Spatial Functional Data Analysis (SDFA)**, this platform moves beyond gene- or domain-level clustering to model continuous 2D/3D pathway activity and spatially varying pathway–phenotype associations across complex tissue sections.

------------------------------------------------------------------------

## Before running SFinx: normalization and batch correction

We strongly recommend normalizing expression data and correcting technical batch effects during preprocessing, **before pathway scoring or multi-slice integration**. SFinx does not perform batch correction.

Choose a method that matches the input needed for each step. For gene-level pathway scoring, use a normalized expression matrix with gene identifiers and apply expression-level batch correction where appropriate (for example, [ComBat](https://bioconductor.org/packages/release/bioc/html/sva.html) for known batches). [Harmony](https://portals.broadinstitute.org/harmony/reference/RunHarmony.html) and [Seurat workflows that return integrated embeddings](https://satijalab.org/seurat/articles/integration.html) can help align batches, but those embeddings should not be used as gene-expression input for pathway scoring.

## Key Capabilities

- **Spatial Fingerprints (SFinx):** Quantitative, programmable representations of molecular signatures across 2D tissue spaces.
- **Spatial Operators:**
  - **Unary Operators:** Spatial autocorrelation (Moran's $I$), activation scaling ($|Z| \ge \text{threshold}$), and 2D kernel density estimations.
  - **Binary Operators:** Union, Intersection (Jaccard Index), Difference, and Maximum (Dominance) maps between pathway signatures.
- **Spatial Functional Data Analysis (SDFA):** Continuous 2D surface modeling and Generalized Additive Models (GAMs) using tensor product B-splines (`mgcv::bam`).
- **Tissue-constrained analysis:** An optional registered mask limits the spots used by the operators and the SDFA model, and leaves off-tissue prediction cells blank.

------------------------------------------------------------------------

## Installation

Install the latest version directly from GitHub:

``` r
# Install remotes if not already available
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

# Install SFinxSDFA
remotes::install_github("mortezahaji/SFinxSDFA")
```

## Included synthetic tissue dataset

The package includes one simulated tissue section with an irregular outline, an interior gap, and two regions where the scores have opposite relationships. The simulated association is positive in the upper-left, negative on the right, and weaker away from those regions. This lets you compare the fitted surface with a known coefficient. Despite their names, neither simulated score measures real pathway activity.

```r
data("synthetic_tissue", package = "SFinxSDFA")
dim(synthetic_tissue$spots)      # 541 x 6
dim(synthetic_tissue$mask)       # 180 x 180
dim(synthetic_tissue$true_beta)  # 180 x 180
head(synthetic_tissue$spots)
```

Each row of `synthetic_tissue$spots` is one simulated measurement spot:

| Column | Meaning |
| --- | --- |
| `spot_id` | Unique synthetic spot identifier. |
| `Longitude` | Horizontal position in simulated units, not geographic longitude. |
| `Latitude` | Vertical position in simulated units, not geographic latitude. |
| `Neutrophil_activation` | Standardized synthetic predictor score with spatial hotspots. |
| `Lupus_nephritis` | Standardized synthetic response score, generated from a smooth baseline, the predictor multiplied by a spatially varying coefficient, and noise. |
| `true_beta` | Known local slope at the spot on the standardized response scale; used for comparison only, never for fitting. |

The list also stores a **180 × 180** logical `mask` (`TRUE` is tissue), a matching `true_beta` raster (`NA` off tissue), image `bounds` of `c(0, 100, 0, 100)` in xmin/xmax/ymin/ymax order, and the simulation `seed` (2026). In both rasters, row 1 is at the top and columns increase left to right. The fitted coefficient surfaces use a separate **65 × 65** grid, with rows indexing longitude and columns indexing latitude.

## Reproduce the example figures

Install the package first and install `plot3D` with `install.packages("plot3D")` if needed. Then run from the repository root:

```sh
Rscript examples/run_example.R
```

The script loads the bundled dataset, fits the model, and writes five PNGs to `images/`. To choose a different directory, run `Rscript examples/run_example.R output/`. The simulation source is in [`data-raw/synthetic_tissue.R`](data-raw/synthetic_tissue.R).

**Simulated vs. fitted coefficient.** The plots use the same color scale, with positive and negative regions shown in contrasting colors.

![Known and fitted spatial coefficients on one color scale](images/Coefficient_Recovery.png)

| Figure | Output |
| --- | --- |
| Unary fingerprint and masked density | ![Unary operator plot](images/Unary_Operator_Plot.png) |
| Binary fingerprints: union, intersection, symmetric difference and dominance | ![Binary operators plot](images/Binary_Operators_Plot.png) |
| Estimate and pointwise 95% bounds on one coefficient scale | ![2D coefficient maps](images/2D_Coefficient_Maps.png) |
| Tissue-constrained coefficient surface | ![3D coefficient surface](images/3D_Coefficient_Surface.png) |

### Use a registered mask

Supply a logical matrix with tissue pixels set to `TRUE`, with row 1 at the top. Give the outer raster bounds in the same coordinate system as the spots:

```r
domain <- tissue_domain(mask, c(xmin, xmax, ymin, ymax))
fit <- FOF_fit(scores_with_coordinates, "response", "predictor",
               k = 5, grid_n = 50, tissue = domain)
```

Pass the same domain as `tissue` to `SFinx_UO()` and `SFinx_BO()`. A background image, if supplied, must already be registered to the mask. Filter rows of the spot-by-gene matrix and coordinate table together before upstream scoring. In the returned coefficient and interval matrices, rows index longitude, columns index latitude, and unpredicted cells are `NA`. The confidence intervals are pointwise, not simultaneous.

For Visium data, `register_tissue()` derives a stain-based mask from the matching high-resolution H&E PNG and Space Ranger positions. Check the alignment and use `domain$observed_in_tissue & tissue_contains(pos$x, pos$y, domain)` to keep the same in-tissue rows in the expression matrix and coordinate table before normalization. The registered image is returned as `domain$image`.

To compare a fitted surface with a 30-degree rotation, run `rotation_check(fit)`. The refit uses the same spots and compares predictions at matched in-domain locations.

The synthetic example starts from pathway scores; it does not rerun deconvolution, H&E registration, gene-set scoring, or the manuscript's pooled model.

# Citation

### If you use SFinxSDFA in your research, please cite our preprint

Hajihosseini, M., Patino-Martinez, E., Ghosal, R., Kaplan, M. J., & Pyne, S. (2026). An automated platform for spatial functional modeling and fingerprint analysis of tissue molecular landscapes. bioRxiv 2026.07.15.738836; doi: <https://doi.org/10.64898/2026.07.15.738836>
