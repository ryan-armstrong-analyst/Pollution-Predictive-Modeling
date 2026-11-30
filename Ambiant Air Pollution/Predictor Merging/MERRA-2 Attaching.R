library(terra)
library(data.table)

# ==============================================================================
# MERRA-2 Monthly Aerosol Diagnostics -> CONUS 5 km grid (Point Optimized)
# Years: 2010-2019 (120 monthly files total)
# Extraction Method: Direct Point Extraction at Centroids (1000x Faster!)
# Collection: M2TMNXAER (tavgM_2d_aer_Nx)
# Variables: AOD (TOTEXTTAU), Surface SO2 (SO2SMASS), Surface SO4 (SO4SMASS)
# ==============================================================================

# ------------------------------------------------------------------------------
# Input files & Folders
# ------------------------------------------------------------------------------
grid_file <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/CONUS_5km_Grid/conus_5km_grid_polygons_5070.gpkg"
centroid_csv <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/CONUS_5km_Grid/conus_5km_grid_centroids_5070_attributes.csv"

# MERRA-2 Input directory
merra2_folder <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/M2TMNXAER_5.12.4-20261130_184027"

# Output directory and files
output_folder <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/MERRA2_Monthly_2010_2019_5km_Summaries"
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

out_csv          <- file.path(output_folder, "merra2_monthly_2010_2019_5km_summary.csv")
out_parquet      <- file.path(output_folder, "merra2_monthly_2010_2019_5km_summary.parquet")
out_missing_csv  <- file.path(output_folder, "merra2_monthly_2010_2019_missingness_summary.csv")
out_diag_csv     <- file.path(output_folder, "merra2_monthly_2010_2019_missingness_diagnostic.csv")
out_diag_parquet <- file.path(output_folder, "merra2_monthly_2010_2019_missingness_diagnostic.parquet")
out_map_gpkg     <- file.path(output_folder, "merra2_monthly_2010_2019_missingness_map.gpkg")

years <- 2010:2019

# Target variables in the M2TMNXAER collection
# Recommended 7-variable multi-pollutant feature set:
core_vars <- c(
  "TOTEXTTAU",   # Total AOD at 550nm
  "SO2SMASS",    # Surface SO2 mass
  "SO4SMASS",    # Surface Sulfate mass
  "BCSMASS",     # Surface Black Carbon mass
  "OCSMASS",     # Surface Organic Carbon mass
  "DUSMASS25",   # Surface Dust (< 2.5 um) mass
  "SSSMASS25"    # Surface Sea Salt (< 2.5 um) mass
)
# ------------------------------------------------------------------------------
# Read Centroids (Highly optimized for speed)
# ------------------------------------------------------------------------------
message("[", Sys.time(), "] Preparing centroid attributes...")
if (file.exists(centroid_csv)) {
  cent_dt <- fread(centroid_csv)
  needed_cent_fields <- c("grid_id", "x_5070", "y_5070", "lon", "lat")
  missing_cent_fields <- setdiff(needed_cent_fields, names(cent_dt))
  
  if (length(missing_cent_fields) > 0) {
    stop("Centroid CSV is missing required field(s): ", paste(missing_cent_fields, collapse = ", "))
  }
  cent_dt <- cent_dt[, ..needed_cent_fields]
} else {
  message("[", Sys.time(), "] Centroid CSV not found; deriving centroids from grid...")
  grid <- vect(grid_file)
  cent <- centroids(grid)
  xy_5070 <- crds(cent)
  cent_ll <- project(cent, "EPSG:4326")
  xy_ll <- crds(cent_ll)
  
  cent_dt <- data.table(
    grid_id = grid$grid_id,
    x_5070 = xy_5070[, 1],
    y_5070 = xy_5070[, 2],
    lon    = xy_ll[, 1],
    lat    = xy_ll[, 2]
  )
}

# Convert centroids table directly into EPSG:4326 SpatVector Points
# This allows us to extract directly from native lat/lon NetCDFs with zero projection lag!
cent_pts <- vect(cent_dt, geom = c("lon", "lat"), crs = "EPSG:4326")

# ------------------------------------------------------------------------------
# Initialize output table
# ------------------------------------------------------------------------------
summary_dt <- data.table(grid_id = cent_dt$grid_id)

# ------------------------------------------------------------------------------
# Process each year
# ------------------------------------------------------------------------------
for (yr in years) {
  
  message("=========================================================")
  message("[", Sys.time(), "] Processing year: ", yr)
  
  # Find NetCDF files for the specified year
  file_pattern <- paste0("MERRA2_.*\\.tavgM_2d_aer_Nx\\.", yr, ".*\\.nc4$")
  nc_files <- list.files(merra2_folder, pattern = file_pattern, full.names = TRUE)
  
  if (length(nc_files) == 0) {
    warning("No MERRA-2 _aer_Nx files found in '", merra2_folder, "' for year: ", yr)
    next
  }
  
  message("[", Sys.time(), "] Found ", length(nc_files), " NetCDF file(s) for year ", yr)
  
  # Process target variables
  for (var in core_vars) {
    message("[", Sys.time(), "] --- Extracting variable: ", var)
    
    r <- tryCatch({
      rast(nc_files, subds = var)
    }, error = function(e) {
      warning("Could not read variable ", var, " from files in year ", yr, ". Skipping.")
      return(NULL)
    })
    
    if (is.null(r)) next
    
    # --------------------------------------------------------------------------
    # Fast Point Extraction (No projection of rasters, no crop required)
    # --------------------------------------------------------------------------
    ext_dt <- as.data.table(extract(r, cent_pts, ID = FALSE))
    
    # Rename variables cleanly
    new_month_names <- sprintf("merra2_%s_%d_%02d", var, yr, seq_len(ncol(ext_dt)))
    setnames(ext_dt, new = new_month_names)
    
    # Bind directly to main summary table
    summary_dt <- cbind(summary_dt, ext_dt)
    
    # --------------------------------------------------------------------------
    # Annual summaries per variable
    # --------------------------------------------------------------------------
    var_month_cols <- sprintf("merra2_%s_%d_%02d", var, yr, 1:ncol(ext_dt))
    
    summary_dt[, paste0("merra2_", var, "_annual_mean_", yr) := rowMeans(.SD, na.rm = TRUE), .SDcols = var_month_cols]
    summary_dt[, paste0("merra2_", var, "_annual_min_", yr)  := do.call(pmin, c(.SD, na.rm = TRUE)), .SDcols = var_month_cols]
    summary_dt[, paste0("merra2_", var, "_annual_max_", yr)  := do.call(pmax, c(.SD, na.rm = TRUE)), .SDcols = var_month_cols]
    
    # Missingness trackers
    summary_dt[, paste0("merra2_", var, "_allmonths_missing_", yr) := rowSums(is.na(.SD)) == length(var_month_cols), .SDcols = var_month_cols]
    summary_dt[, paste0("merra2_", var, "_pct_months_missing_", yr) := 100 * rowSums(is.na(.SD)) / length(var_month_cols), .SDcols = var_month_cols]
  }
  
  message("[", Sys.time(), "] Finished year: ", yr)
}

# ------------------------------------------------------------------------------
# Build missingness summary table
# ------------------------------------------------------------------------------
message("[", Sys.time(), "] Building missingness summary table...")
missing_list <- list()

for (var in core_vars) {
  for (yr in years) {
    
    miss_col <- paste0("merra2_", var, "_allmonths_missing_", yr)
    pctmiss_col <- paste0("merra2_", var, "_pct_months_missing_", yr)
    
    if (!(miss_col %in% names(summary_dt))) {
      next
    }
    
    n_total   <- nrow(summary_dt)
    n_missing <- summary_dt[, sum(get(miss_col), na.rm = TRUE)]
    n_nonmiss <- n_total - n_missing
    
    missing_list[[length(missing_list) + 1]] <- data.table(
      variable = paste0("merra2_", var),
      year = yr,
      total_grid_cells = n_total,
      non_missing_cells = n_nonmiss,
      missing_cells_all_12_months = n_missing,
      pct_non_missing = round(100 * n_nonmiss / n_total, 4),
      pct_missing_all_12_months = round(100 * n_missing / n_total, 4),
      mean_pct_months_missing_across_cells = round(summary_dt[, mean(get(pctmiss_col), na.rm = TRUE)], 4),
      max_pct_months_missing_across_cells = round(summary_dt[, max(get(pctmiss_col), na.rm = TRUE)], 4)
    )
  }
}
missing_summary_dt <- rbindlist(missing_list, fill = TRUE)

# ------------------------------------------------------------------------------
# Build diagnostic table
# ------------------------------------------------------------------------------
message("[", Sys.time(), "] Building diagnostic table...")
diag_dt <- merge(
  cent_dt,
  summary_dt,
  by = "grid_id",
  all.x = TRUE,
  sort = FALSE
)

# ------------------------------------------------------------------------------
# Build optional map layer
# ------------------------------------------------------------------------------
message("[", Sys.time(), "] Building map layer...")
grid <- vect(grid_file) # Ensure polygon geometry is loaded for final map export
grid_map <- grid
grid_map <- merge(grid_map, diag_dt, by = "grid_id", all.x = TRUE)

# ------------------------------------------------------------------------------
# Write outputs
# ------------------------------------------------------------------------------
message("[", Sys.time(), "] Writing main summary CSV...")
fwrite(summary_dt, out_csv)

if (requireNamespace("arrow", quietly = TRUE)) {
  message("[", Sys.time(), "] Writing main summary Parquet...")
  arrow::write_parquet(summary_dt, out_parquet)
} else {
  message("[", Sys.time(), "] Package 'arrow' not installed; skipping main summary Parquet.")
}

message("[", Sys.time(), "] Writing missingness summary CSV...")
fwrite(missing_summary_dt, out_missing_csv)

message("[", Sys.time(), "] Writing diagnostic CSV...")
fwrite(diag_dt, out_diag_csv)

# ------------------------------------------------------------------------------
# Console summary
# ------------------------------------------------------------------------------
message("[", Sys.time(), "] Missingness summary:")
print(missing_summary_dt)
message("[", Sys.time(), "] Done.")
