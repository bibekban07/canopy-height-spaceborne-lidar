if (!require("pacman")) install.packages("pacman")
pacman::p_load(readr, dplyr, ranger, sf, gstat)

DATA_DIR    <- file.path(getwd(), "data")
RESULTS_DIR <- file.path(getwd(), "results")
dir.create(RESULTS_DIR, recursive = TRUE, showWarnings = FALSE)

train_file  <- file.path(DATA_DIR, "sample_training_pts.csv")
als_pt_file <- file.path(DATA_DIR, "sample_als_validation_pts.csv")
stopifnot(file.exists(train_file), file.exists(als_pt_file))

df_train <- read_csv(train_file, show_col_types = FALSE)
df_als   <- read_csv(als_pt_file, show_col_types = FALSE)

if ("sensor_origin" %in% names(df_train)) df_train$sensor_origin <- as.factor(df_train$sensor_origin)
if ("sensor_origin" %in% names(df_als))   df_als$sensor_origin   <- factor(df_als$sensor_origin, levels = levels(df_train$sensor_origin))

lon_tr  <- intersect(c("lon", "longitude", "x"), tolower(names(df_train)))[1]
lat_tr  <- intersect(c("lat", "latitude", "y"), tolower(names(df_train)))[1]
lon_als <- intersect(c("lon", "longitude", "x"), tolower(names(df_als)))[1]
lat_als <- intersect(c("lat", "latitude", "y"), tolower(names(df_als)))[1]

# Exact 15 predictors from Table S1 (Master Combined Fusion, 30 m)
preds_top <- c(
  "topo_northness", "topo_eastness", "topo_slope", "topo_elevation",
  "canopy_cover_pct", "sensor_origin",
  "landsat8_green", "landsat8_swir2", "landsat8_red", "landsat8_blue",
  "sentinel2_ndre", "sentinel2_red", "sentinel2_rervi",
  "sentinel1_vh_backscatter", "sentinel1_vv_backscatter"
)

preds_mean <- c(
  "topo_northness", "topo_eastness", "topo_slope", "topo_elevation",
  "canopy_cover_pct", "sensor_origin",
  "landsat8_swir2", "landsat8_green", "landsat8_red", "landsat8_ndvi",
  "sentinel2_swir2", "sentinel2_red", "sentinel2_ndre",
  "sentinel1_vh_backscatter", "sentinel1_vv_backscatter"
)

get_metrics <- function(actual, predicted, target_name, eval_mode, model_name) {
  rmse  <- sqrt(mean((actual - predicted)^2, na.rm = TRUE))
  r2    <- cor(actual, predicted, use = "complete.obs")^2
  mae   <- mean(abs(actual - predicted), na.rm = TRUE)
  bias  <- mean(predicted - actual, na.rm = TRUE)
  rrmse <- (rmse / mean(actual, na.rm = TRUE)) * 100
  data.frame(
    Target = target_name, Validation = eval_mode, Model = model_name,
    N_Points = length(na.omit(actual)),
    R2 = round(r2, 4), RMSE = round(rmse, 2), rRMSE = round(rrmse, 2),
    MAE = round(mae, 2), Bias = round(bias, 2)
  )
}

run_rfrk_kriging <- function(train_df, test_df, rf_model, target_col, rf_test_preds, lon_col_tr, lat_col_tr, lon_col_te, lat_col_te) {
  train_df$residual <- train_df[[target_col]] - rf_model$predictions
  
  sf_train <- train_df %>%
    filter(!is.na(residual), !is.na(.data[[lon_col_tr]]), !is.na(.data[[lat_col_tr]])) %>%
    st_as_sf(coords = c(lon_col_tr, lat_col_tr), crs = 4326) %>%
    st_transform(crs = 5070)
  
  sf_test <- test_df %>%
    filter(!is.na(.data[[lon_col_te]]), !is.na(.data[[lat_col_te]])) %>%
    st_as_sf(coords = c(lon_col_te, lat_col_te), crs = 4326) %>%
    st_transform(crs = 5070)
  
  res_var    <- var(sf_train$residual, na.rm = TRUE)
  init_model <- vgm(psill = res_var * 0.5, model = "Sph", range = 4000, nugget = res_var * 0.5)
  exp_vgm    <- variogram(residual ~ 1, data = sf_train, cutoff = 10000, width = 500)
  fit_vgm    <- tryCatch(fit.variogram(exp_vgm, init_model), error = function(e) init_model)
  
  kriged <- krige(
    residual ~ 1,
    locations   = sf_train,
    newdata     = sf_test,
    model       = fit_vgm,
    nmax        = 24,
    debug.level = 0
  )
  
  return(rf_test_preds + kriged$var1.pred)
}

rfrk_results <- data.frame()

for (tgt in c("Top", "Mean")) {
  target_col   <- if (tgt == "Top") intersect(c("rh98", "target_height_m", "h_canopy"), names(df_train))[1] else intersect(c("rh50", "target_mean_height_m", "h_mean_canopy"), names(df_train))[1]
  final_preds  <- if (tgt == "Top") preds_top else preds_mean
  clean_target <- if (tgt == "Top") "Top Canopy (H_top)" else "Mean Canopy (H_mean)"
  obs_col      <- if (tgt == "Top") intersect(c("Observed_ALS_Top", "Observed_ALS"), names(df_als))[1] else intersect(c("Observed_ALS_Mean", "Observed_ALS"), names(df_als))[1]
  
  # ------------------------------------------------------------------
  # 1. INTERNAL VALIDATION (Tier 1: 80/20 Random Split)
  # ------------------------------------------------------------------
  set.seed(42)
  train_idx <- sample(seq_len(nrow(df_train)), 0.8 * nrow(df_train))
  d_train   <- df_train[train_idx, ]
  d_test    <- df_train[-train_idx, ]
  
  rf_t1 <- ranger(
    as.formula(paste(target_col, "~", paste(final_preds, collapse = "+"))),
    data = d_train, num.trees = 500, seed = 42, num.threads = 1
  )
  p_rf_t1   <- predict(rf_t1, data = d_test)$predictions
  p_rfrk_t1 <- run_rfrk_kriging(d_train, d_test, rf_t1, target_col, p_rf_t1, lon_tr, lat_tr, lon_tr, lat_tr)
  
  rfrk_results <- rbind(
    rfrk_results,
    get_metrics(d_test[[target_col]], p_rf_t1,   clean_target, "Internal_Tier1_Random", "RF"),
    get_metrics(d_test[[target_col]], p_rfrk_t1, clean_target, "Internal_Tier1_Random", "RFRK")
  )
  
  # ------------------------------------------------------------------
  # 2. EXTERNAL VALIDATION (Independent ALS Reference Points)
  # ------------------------------------------------------------------
  set.seed(42)
  rf_full <- ranger(
    as.formula(paste(target_col, "~", paste(final_preds, collapse = "+"))),
    data = df_train, num.trees = 500, seed = 42, num.threads = 1
  )
  p_rf_als   <- predict(rf_full, data = df_als)$predictions
  p_rfrk_als <- run_rfrk_kriging(df_train, df_als, rf_full, target_col, p_rf_als, lon_tr, lat_tr, lon_als, lat_als)
  
  obs_als   <- df_als[[obs_col]]
  valid_idx <- which(!is.na(obs_als) & !is.na(p_rf_als) & !is.na(p_rfrk_als) & obs_als > 0)
  
  rfrk_results <- rbind(
    rfrk_results,
    get_metrics(obs_als[valid_idx], p_rf_als[valid_idx],   clean_target, "External_ALS_Points", "RF"),
    get_metrics(obs_als[valid_idx], p_rfrk_als[valid_idx], clean_target, "External_ALS_Points", "RFRK")
  )
}

print(as.data.frame(rfrk_results))
write_csv(rfrk_results, file.path(RESULTS_DIR, "Sample_RF_vs_RFRK_Comparison.csv"))