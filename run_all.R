# ==============================================================================
# One-Click Reproducibility Runner (Sample Demonstration Dataset)
# Executes scripts 01-05 in sequence from the repository root.
# Note: Script 06 requires full-landscape GeoTIFF rasters (omitted on GitHub).
# ==============================================================================

scripts_to_run <- c(
  "scripts/01_semivariogram_spatial_blocks.R",
  "scripts/02_master_fusion_and_four_tier_validation.R",
  "scripts/03_permutation_feature_importance.R",
  "scripts/04_als_independent_validation.R",
  "scripts/05_rfrk_residual_kriging.R"
)

cat("=== Starting reproducible pipeline (seed = 42) ===\n")
for (s in scripts_to_run) {
  cat(sprintf("\n--> Running %s ...\n", s))
  source(s, local = new.env())
}
cat("\n=== Pipeline complete! All outputs saved to ./results/ ===\n")