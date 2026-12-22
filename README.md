# Cross-Platform GEDI and ICESat-2 Spaceborne LiDAR Integration and Multi-Sensor Satellite Data Fusion for Canopy Height Estimation in Fragmented Temperate Hardwood Forests

This repository provides open-source, reproducible R code and demonstration datasets (a 5,000-row training sample and corresponding validation subsets) accompanying the research manuscript submitted to *Remote Sensing*:

> **"Cross-Platform GEDI and ICESat-2 Spaceborne LiDAR Integration and Multi-Sensor Satellite Data Fusion for Canopy Height Estimation in Fragmented Temperate Hardwood Forests"**

---

## Repository Structure

```text
canopy-height-spaceborne-lidar/
|-- data/
|   |-- sample_training_pts.csv          # 5,000-row stratified demonstration sample
|   |-- sample_val15m.csv                # 15 m co-located sub-pixel holdout validation subset
|   |-- sample_val001deg.csv             # 0.001 deg stand-scale holdout validation subset
|   `-- sample_als_validation_pts.csv    # Independent airborne LiDAR (ALS) reference subset (1,647 points)
|-- scripts/
|   |-- 01_semivariogram_spatial_blocks.R              # Empirical variogram modeling justifying spatial block sizes
|   |-- 02_master_fusion_and_four_tier_validation.R    # 4-tier validation pipeline (Random, Spatial, 15m, 0.001 deg)
|   |-- 03_permutation_feature_importance.R            # Permutation Feature Importance (PFI) across 5 domains
|   |-- 04_als_independent_validation.R                # Independent ALS point validation and plotting
|   |-- 05_rfrk_residual_kriging.R                     # RF vs. RFRK comparison (Internal Tier 1 vs. External ALS)
|   `-- 06_als_wall_to_wall_nlcd_masked_reference.R    # Reference production script for NLCD-masked wall-to-wall ALS validation
|-- results/                             # Output tables, validation matrices, and publication figures
|-- run_all.R                            # One-click runner executing scripts 01-05 in isolated environments
|-- .gitignore
`-- README.md
```

---

## Demonstration Data Note

The CSV files in `data/` are representative demonstration subsets sampled across Southern Illinois. They allow immediate execution and functional verification of the complete modeling and validation pipeline on standard workstations without requiring multi-gigabyte spatial raster downloads.

*Note: Outputs produced from the demonstration CSV files in `data/` are intended strictly to verify pipeline execution and reproducibility of modeling steps (with fixed `seed = 42` and Table S1 predictor sets). They will differ numerically from the full-study metrics reported in the manuscript (Tables 3–5 and Figures 3–4, S2), which were generated using the complete Greater Shawnee National Forest predictor stacks and ALS rasters.*

Regional wall-to-wall multi-spectral satellite stacks (Landsat 8, Sentinel-1 SAR, Sentinel-2 Red-Edge, Topography) and continuous Airborne Laser Scanning (ALS) canopy height models required for `06_als_wall_to_wall_nlcd_masked_reference.R` are omitted due to larger file size and repository storage limits and permanently archived under institutional repositories upon final publication.

---

## Reproduction Instructions

Open R or RStudio with the working directory set to the project root (`canopy-height-spaceborne-lidar`).

### Option 1: One-Click Run (Scripts 01–05)

```R
source("run_all.R")
```

### Option 2: Run Individual Scripts

```R
source("scripts/01_semivariogram_spatial_blocks.R")
source("scripts/02_master_fusion_and_four_tier_validation.R")
source("scripts/03_permutation_feature_importance.R")
source("scripts/04_als_independent_validation.R")
source("scripts/05_rfrk_residual_kriging.R")
```

*Script `06_als_wall_to_wall_nlcd_masked_reference.R` is provided for methodological transparency and requires local paths to the full-landscape GeoTIFF rasters.*
