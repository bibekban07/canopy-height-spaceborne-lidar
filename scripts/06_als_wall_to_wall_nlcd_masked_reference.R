# ==============================================================================
# REFERENCE SCRIPT: NLCD WOODY-MASKED WALL-TO-WALL ALS VALIDATION (RF vs. RFRK)
# Note: Requires full-landscape predictor stacks and snapped ALS CHM rasters
#       (omitted from GitHub due to repository storage limits).
# ==============================================================================

library(dplyr)
library(readr)
library(ranger)
library(terra)
library(gstat)
library(sf)
library(ggplot2)
library(viridis)
library(parallel)

# Update these local paths to match your workstation
BASE_DIR       <- "path/to/your/project"
WORK_DIR       <- file.path(BASE_DIR, "New_objectives_BB")
OUT_DIR        <- file.path(WORK_DIR, "Results", "Combined_Fusion_Results", "ALS_Forest_Masked_Benchmark")
WOODY_MASK_REF <- file.path(WORK_DIR, "Objective_4", "data_analysis_objective4", "Predictor_Stacks", "PredictorStack_2024_ForestMasked_15bands_30m.tif")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

resolutions <- c("30m", "90m")
targets     <- c("Mean", "Top")

# Exact 15 predictors from Table S1 (Master Combined Fusion)
table_s1_vars <- list(
  "30m_Mean" = c("topo_northness", "topo_eastness", "topo_slope", "topo_elevation",
                 "canopy_cover_pct", "sensor_origin",
                 "landsat8_swir2", "landsat8_green", "landsat8_red", "landsat8_ndvi",
                 "sentinel2_swir2", "sentinel2_red", "sentinel2_ndre",
                 "sentinel1_vh_backscatter", "sentinel1_vv_backscatter"),
  "30m_Top"  = c("topo_northness", "topo_eastness", "topo_slope", "topo_elevation",
                 "canopy_cover_pct", "sensor_origin",
                 "landsat8_green", "landsat8_swir2", "landsat8_red", "landsat8_blue",
                 "sentinel2_ndre", "sentinel2_red", "sentinel2_rervi",
                 "sentinel1_vh_backscatter", "sentinel1_vv_backscatter"),
  "90m_Mean" = c("topo_northness", "topo_eastness", "topo_slope", "topo_elevation",
                 "canopy_cover_pct", "sensor_origin",
                 "landsat8_red", "landsat8_green", "landsat8_ndvi", "landsat8_swir2",
                 "sentinel2_red", "sentinel2_rervi", "sentinel2_ndre",
                 "sentinel1_vh_backscatter", "sentinel1_vh_vv_diff"),
  "90m_Top"  = c("topo_northness", "topo_eastness", "topo_slope", "topo_elevation",
                 "canopy_cover_pct", "sensor_origin",
                 "landsat8_green", "landsat8_red", "landsat8_swir2", "landsat8_ndvi",
                 "sentinel2_red", "sentinel2_rervi", "sentinel2_ndre",
                 "sentinel1_vh_backscatter", "sentinel1_vh_vv_diff")
)

als_wall_forest_metrics <- data.frame()

get_metrics <- function(actual, predicted, model_name, res, target) {
  valid     <- complete.cases(actual, predicted)
  actual    <- actual[valid]
  predicted <- predicted[valid]
  rmse  <- sqrt(mean((actual - predicted)^2))
  r2    <- cor(actual, predicted)^2
  mae   <- mean(abs(actual - predicted))
  bias  <- mean(predicted - actual)
  rrmse <- (rmse / mean(actual)) * 100
  data.frame(
    Resolution = res, Target = target, Model = model_name,
    R2 = round(r2, 4), RMSE = round(rmse, 2), rRMSE = round(rrmse, 2),
    MAE = round(mae, 2), Bias = round(bias, 2)
  )
}

parallel_krige <- function(train_sf, newdata_sf, v_mod, nmax = 24) {
  n_cores <- max(1, parallel::detectCores() - 1)
  if (nrow(newdata_sf) < 2000 || n_cores == 1) {
    return(krige(OOB_Residual ~ 1, locations = train_sf, newdata = newdata_sf,
                 model = v_mod, nmax = nmax, debug.level = 0)$var1.pred)
  }
  chunks <- split(seq_len(nrow(newdata_sf)), cut(seq_len(nrow(newdata_sf)), n_cores, labels = FALSE))
  cl <- parallel::makeCluster(n_cores)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, varlist = c("train_sf", "newdata_sf", "v_mod", "nmax"), envir = environment())
  parallel::clusterEvalQ(cl, { library(gstat); library(sf) })
  res_list <- parallel::parLapply(cl, chunks, function(idx) {
    krige(OOB_Residual ~ 1, locations = train_sf, newdata = newdata_sf[idx, ],
          model = v_mod, nmax = nmax, debug.level = 0)$var1.pred
  })
  unlist(res_list, use.names = FALSE)
}

generate_density_plot <- function(df_eval, metrics, plot_title) {
  anno_text <- sprintf("R² = %.2f, RMSE = %.2f m\nrRMSE = %.2f%%, MAE = %.2f m\nBias = %.2f m",
                       metrics$R2, metrics$RMSE, metrics$rRMSE, metrics$MAE, metrics$Bias)
  ggplot(df_eval, aes(x = Observed, y = Estimated)) +
    geom_bin2d(bins = 75) +
    scale_fill_viridis_c(option = "viridis", trans = "log10", name = "Pixel Count") +
    geom_abline(intercept = 0, slope = 1, color = "black", linewidth = 1.1) +
    annotate("text", x = 2, y = 41.5, label = anno_text, hjust = 0, size = 4.3, fontface = "bold") +
    scale_x_continuous(limits = c(0, 45), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 45), expand = c(0, 0)) +
    theme_bw() +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border     = element_rect(colour = "black", fill = NA, linewidth = 1.4),
      plot.title       = element_text(hjust = 0.5, face = "bold", size = 13),
      axis.title       = element_text(size = 13),
      axis.text        = element_text(size = 11),
      legend.position  = "right"
    ) +
    labs(title = plot_title, x = "Observed ALS Canopy Height (m)", y = "Estimated Canopy Height (m)") +
    coord_fixed(ratio = 1)
}

woody_ref_band1  <- rast(WOODY_MASK_REF)[[1]]
woody_binary_30m <- ifel(!is.na(woody_ref_band1), 1, NA)

for (res in resolutions) {
  stack_path  <- file.path(WORK_DIR, "Master Stack", sprintf("Final_Predictor_stack_corrected_names_%s.tif", res))
  master_grid <- rast(stack_path)
  names(master_grid) <- tolower(names(master_grid))
  
  train_file <- file.path(WORK_DIR, "ML_Training_Data", "Combined_Fusion_Scenario",
                          sprintf("TRAIN_Fusion_Pool_Predictor_Matrix_%s_Combined_Master_Scenario.csv", res))
  df_train <- read_csv(train_file, show_col_types = FALSE)
  if ("sensor_origin" %in% names(df_train)) df_train$sensor_origin <- as.factor(df_train$sensor_origin)
  
  for (tgt in targets) {
    key         <- paste0(res, "_", tgt)
    final_preds <- table_s1_vars[[key]]
    file_suffix <- ifelse(tgt == "Mean", "Mean", "98th")
    als_path    <- file.path(BASE_DIR, "Lidar_Data", "DEM_DSM", sprintf("CHM_%s_%s_Snapped.tif", file_suffix, res))
    als_raster  <- rast(als_path)
    names(als_raster) <- "Observed_ALS"
    
    woody_proj        <- project(woody_binary_30m, crs(als_raster), method = "near")
    woody_cropped     <- crop(woody_proj, ext(als_raster))
    forest_aligned    <- resample(woody_cropped, als_raster, method = "near")
    als_forest_raster <- mask(als_raster, forest_aligned)
    master_cropped    <- crop(master_grid, ext(als_forest_raster))
    val_df_master     <- as.data.frame(c(als_forest_raster, master_cropped), xy = TRUE, na.rm = TRUE)
    
    target_col <- if (tgt == "Mean") {
      intersect(c("rh50", "target_mean_height_m", "h_mean_canopy"), names(df_train))[1]
    } else {
      intersect(c("rh98", "target_height_m", "h_canopy"), names(df_train))[1]
    }
    
    set.seed(42)
    rf_model <- ranger(as.formula(paste(target_col, "~", paste(final_preds, collapse = "+"))),
                       data = df_train, num.trees = 500, seed = 42)
    
    df_train$Predicted_OOB <- rf_model$predictions
    df_train$OOB_Residual  <- df_train[[target_col]] - df_train$Predicted_OOB
    
    train_sf <- st_as_sf(df_train, coords = c("lon", "lat"), crs = 4326) %>%
      st_transform(crs(als_forest_raster))
    
    res_var <- var(train_sf$OOB_Residual, na.rm = TRUE)
    v_emp   <- variogram(OOB_Residual ~ 1, data = train_sf, cutoff = 10000, width = 500)
    v_mod   <- tryCatch(
      fit.variogram(v_emp, model = vgm(psill = res_var * 0.5, model = "Sph", range = 4000, nugget = res_var * 0.5)),
      error = function(e) vgm(psill = res_var * 0.5, model = "Sph", range = 4000, nugget = res_var * 0.5)
    )
    
    val_df_model <- val_df_master
    if ("sensor_origin" %in% final_preds) {
      val_df_model$sensor_origin <- factor("ICESat-2", levels = levels(df_train$sensor_origin))
    }
    
    rf_cont_pred    <- predict(rf_model, data = val_df_model)$predictions
    val_pixels_sf   <- st_as_sf(val_df_model[, c("x", "y")], coords = c("x", "y"), crs = crs(als_forest_raster))
    krig_wall_preds <- parallel_krige(train_sf, val_pixels_sf, v_mod, nmax = 24)
    rfrk_cont_pred  <- rf_cont_pred + krig_wall_preds
    
    m_rf_wall   <- get_metrics(val_df_model$Observed_ALS, rf_cont_pred,   "RF",   res, tgt)
    m_rfrk_wall <- get_metrics(val_df_model$Observed_ALS, rfrk_cont_pred, "RFRK", res, tgt)
    als_wall_forest_metrics <- rbind(als_wall_forest_metrics, m_rf_wall, m_rfrk_wall)
    
    ggsave(file.path(OUT_DIR, sprintf("Fig3_ALS_WallToWall_Forest_RF_%s_%s.png", res, tgt)),
           plot = generate_density_plot(data.frame(Observed = val_df_model$Observed_ALS, Estimated = rf_cont_pred),
                                        m_rf_wall, sprintf("%s Master Combined Fusion (%s Canopy)\nALS Wall-to-Wall Validation - RF", res, tgt)),
           width = 6.5, height = 6, dpi = 300)
    ggsave(file.path(OUT_DIR, sprintf("ALS_WallToWall_Forest_RFRK_%s_%s.png", res, tgt)),
           plot = generate_density_plot(data.frame(Observed = val_df_model$Observed_ALS, Estimated = rfrk_cont_pred),
                                        m_rfrk_wall, sprintf("%s Master Combined Fusion (%s Canopy)\nALS Wall-to-Wall Validation - RFRK", res, tgt)),
           width = 6.5, height = 6, dpi = 300)
  }
}

write_csv(als_wall_forest_metrics, file.path(OUT_DIR, "Table4_PartB_ALS_WallToWall_Forest_RF_vs_RFRK.csv"))
print(als_wall_forest_metrics)