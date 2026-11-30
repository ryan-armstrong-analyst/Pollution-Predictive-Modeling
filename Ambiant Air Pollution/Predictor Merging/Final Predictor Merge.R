library(terra)
library(data.table)

# ==============================================================================
# Master Predictor Integration & Grid Fusion -> Clean Air Pollution Data
# 1. Static Master: 1 row per grid_id (CSV, Parquet, GeoPackages)
# 2. Long Spatiotemporal Panel: 1 row per grid_id x year x month (2010-2019)
#    Collapses ~1,000 wide monthly columns into clean predictor variables!
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. File Paths
# ------------------------------------------------------------------------------
output_dir <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Clean Air Pollution Data"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Grid geometries and coordinate attributes
grid_poly_file     <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/CONUS_5km_Grid/conus_5km_grid_polygons_5070.gpkg"
cent_csv_file      <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/CONUS_5km_Grid/conus_5km_grid_centroids.csv"
cent_parquet_file  <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/CONUS_5km_Grid/conus_5km_grid_centroids.parquet"
cent_gpkg_4326     <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/CONUS_5km_Grid/conus_5km_grid_centroids_4326.gpkg"
boundary_gpkg_5070 <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/CONUS_5km_Grid/conus_boundary_5070.gpkg"

# Static Predictor summary files (1 row per grid_id)
landfire_file <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/LANDFIRE_Elevation_5km_Summaries/landfire_elevation_5km_summary.csv"
tiger_file    <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/TIGER_Infrastructure_5km_Summaries/tiger_infrastructure_5km_summary.csv"
nlcd_file     <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/NLCD_2000_5km_Summaries/nlcd_2000_5km_summary_compact.csv"
landscan_file <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/LandScan_2010_5km_Summaries/landscan_2010_5km_summary.csv"

# Wide Monthly Predictor files (to be reshaped to Long!)
merra2_file   <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/MERRA2_Monthly_2010_2019_5km_Summaries/merra2_monthly_2010_2019_5km_summary.csv"
daymet_file   <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/Daymet_Prcp_Monthly_2010_2019_5km_Summaries/daymet_prcp_monthly_2010_2019_5km_summary.csv"

# Output files in Clean Air Pollution Data
out_static_csv       <- file.path(output_dir, "conus_5km_static_predictors.csv")
out_static_parquet   <- file.path(output_dir, "conus_5km_static_predictors.parquet")

out_long_parquet     <- file.path(output_dir, "conus_5km_monthly_panel_2010_2019_long.parquet")
out_long_csv         <- file.path(output_dir, "conus_5km_monthly_panel_2010_2019_long.csv")

out_cent_gpkg_4326   <- file.path(output_dir, "conus_5km_grid_centroids_4326.gpkg")
out_poly_gpkg_5070   <- file.path(output_dir, "conus_5km_grid_polygons_5070.gpkg")
out_bound_gpkg_5070  <- file.path(output_dir, "conus_boundary_5070.gpkg")

# ------------------------------------------------------------------------------
# 2. Helper Function to Safely Merge Static Files by grid_id
# ------------------------------------------------------------------------------
merge_by_grid_id <- function(base_dt, filepath, label) {
  if (!file.exists(filepath)) {
    warning("[SKIP] File not found for ", label, ": ", filepath)
    return(base_dt)
  }
  message("[", Sys.time(), "] Reading & merging static: ", label, "...")
  dt_new <- fread(filepath)
  
  if (!("grid_id" %in% names(dt_new))) {
    stop("Column 'grid_id' not found in ", filepath)
  }
  
  # Drop any duplicate coordinate/attribute columns already in base_dt
  dup_cols <- setdiff(intersect(names(base_dt), names(dt_new)), "grid_id")
  if (length(dup_cols) > 0) {
    dt_new[, (dup_cols) := NULL]
  }
  
  setkey(dt_new, grid_id)
  base_dt <- merge(base_dt, dt_new, by = "grid_id", all.x = TRUE)
  return(base_dt)
}

# ------------------------------------------------------------------------------
# 3. Load Base Centroids & Merge Static Predictors
# ------------------------------------------------------------------------------
message("[", Sys.time(), "] Loading base centroid coordinates...")
if (file.exists(cent_parquet_file) && requireNamespace("arrow", quietly = TRUE)) {
  static_dt <- as.data.table(arrow::read_parquet(cent_parquet_file))
} else {
  static_dt <- fread(cent_csv_file)
}
setkey(static_dt, grid_id)

# Merge the 4 static layers
static_dt <- merge_by_grid_id(static_dt, landfire_file, "LANDFIRE Elevation & TPI")
static_dt <- merge_by_grid_id(static_dt, tiger_file,    "TIGER Infrastructure")
static_dt <- merge_by_grid_id(static_dt, nlcd_file,     "NLCD 2000 Land Cover")
static_dt <- merge_by_grid_id(static_dt, landscan_file, "LandScan 2010 Population")

message("[", Sys.time(), "] Writing Static Predictors CSV & Parquet...")
fwrite(static_dt, out_static_csv)
if (requireNamespace("arrow", quietly = TRUE)) {
  arrow::write_parquet(static_dt, out_static_parquet)
}

# ------------------------------------------------------------------------------
# 4. Write Enriched Spatial GeoPackages (Polygons, Centroids, Boundary)
# ------------------------------------------------------------------------------
if (file.exists(grid_poly_file)) {
  message("[", Sys.time(), "] Writing enriched Polygon GeoPackage (EPSG:5070)...")
  grid_poly <- vect(grid_poly_file)
  dup_poly_cols <- setdiff(intersect(names(grid_poly), names(static_dt)), "grid_id")
  if (length(dup_poly_cols) > 0) grid_poly <- grid_poly[, !(names(grid_poly) %in% dup_poly_cols)]
  grid_poly <- merge(grid_poly, static_dt, by = "grid_id", all.x = TRUE)
  writeVector(grid_poly, out_poly_gpkg_5070, overwrite = TRUE)
}

if (file.exists(cent_gpkg_4326)) {
  message("[", Sys.time(), "] Writing enriched Centroid GeoPackage (EPSG:4326)...")
  cent_vec <- vect(cent_gpkg_4326)
  dup_cent_cols <- setdiff(intersect(names(cent_vec), names(static_dt)), "grid_id")
  if (length(dup_cent_cols) > 0) cent_vec <- cent_vec[, !(names(cent_vec) %in% dup_cent_cols)]
  cent_vec <- merge(cent_vec, static_dt, by = "grid_id", all.x = TRUE)
  writeVector(cent_vec, out_cent_gpkg_4326, overwrite = TRUE)
}

if (file.exists(boundary_gpkg_5070)) {
  message("[", Sys.time(), "] Copying CONUS Boundary GeoPackage...")
  file.copy(boundary_gpkg_5070, out_bound_gpkg_5070, overwrite = TRUE)
}

# ==============================================================================
# 5. Reshape Wide Monthly Tables (Daymet & MERRA-2) -> Clean Long Panel
# ==============================================================================
message("---------------------------------------------------------")
message("[", Sys.time(), "] Reshaping wide monthly predictors into Long Panel...")

# --- 5A. Reshape Daymet Wide -> Long ---
daymet_long <- NULL
if (file.exists(daymet_file)) {
  message("[", Sys.time(), "] Reading Daymet wide table...")
  daymet_wide <- fread(daymet_file)
  
  # Identify monthly columns containing YYYY_MM or YYYY-MM patterns (e.g. prcp_2010_01)
  m_cols_daymet <- grep("(20[0-9]{2})[_-]?([0-1][0-9])", names(daymet_wide), value = TRUE)
  # Exclude annual totals or multi-year summaries if any (only keep monthly)
  m_cols_daymet <- m_cols_daymet[grepl("(201[0-9])[_-](0[1-9]|1[0-2])", m_cols_daymet)]
  
  message("[", Sys.time(), "] Melting ", length(m_cols_daymet), " Daymet monthly columns to long...")
  daymet_long <- melt(
    daymet_wide[, c("grid_id", m_cols_daymet), with = FALSE],
    id.vars = "grid_id",
    variable.name = "col_name",
    value.name = "daymet_prcp_mm",
    variable.factor = FALSE
  )
  rm(daymet_wide); gc()
  
  # Extract year and month using regex
  daymet_long[, year  := as.integer(sub(".*(201[0-9])[_-](0[1-9]|1[0-2]).*", "\\1", col_name))]
  daymet_long[, month := as.integer(sub(".*(201[0-9])[_-](0[1-9]|1[0-2]).*", "\\2", col_name))]
  daymet_long[, col_name := NULL]
  setkey(daymet_long, grid_id, year, month)
}

# --- 5B. Reshape MERRA-2 Wide -> Long ---
merra2_long <- NULL
if (file.exists(merra2_file)) {
  message("[", Sys.time(), "] Reading MERRA-2 wide table...")
  merra2_wide <- fread(merra2_file)
  
  # Predictor variable profiles
  merra_vars <- c("TOTEXTTAU", "SO2SMASS", "SO4SMASS", "BCSMASS", "OCSMASS", "DUSMASS25", "SSSMASS25")
  
  # Locate strictly monthly variables matching "merra2_VAR_YYYY_MM"
  all_merra_mcols <- grep("^merra2_.*_201[0-9]_(0[1-9]|1[0-2])$", names(merra2_wide), value = TRUE)
  
  # Create list of sorted lists to guide parallel melting
  measure_list <- lapply(merra_vars, function(v) {
    cols <- grep(paste0("^merra2_", v, "_201[0-9]_(0[1-9]|1[0-2])$"), all_merra_mcols, value = TRUE)
    sort(cols)
  })
  names(measure_list) <- merra_vars
  
  # Remove any variables not populated
  measure_list <- measure_list[sapply(measure_list, length) > 0]
  if (length(measure_list) == 0) {
    stop("No matching MERRA-2 monthly variables found. Verify column formatting matches 'merra2_[VAR]_[YYYY]_[MM]'")
  }
  
  # Extract chronological indices to map back to year/month
  first_var_cols <- measure_list[[1]]
  ym_lookup <- data.table(
    time_idx = seq_along(first_var_cols),
    year     = as.integer(sub("^merra2_.*_([0-9]{4})_([0-9]{2})$", "\\1", first_var_cols)),
    month    = as.integer(sub("^merra2_.*_([0-9]{4})_([0-9]{2})$", "\\2", first_var_cols))
  )
  
  message("[", Sys.time(), "] Melting MERRA-2 (", length(first_var_cols), 
          " months across ", length(measure_list), " variables) in parallel...")
  
  keep_cols <- c("grid_id", unlist(measure_list))
  merra2_long <- melt(
    merra2_wide[, ..keep_cols],
    id.vars = "grid_id",
    measure.vars = measure_list,
    value.name = merra_vars, # Sets long variables as standard names directly!
    variable.name = "time_idx"
  )
  rm(merra2_wide); gc()
  
  merra2_long[, time_idx := as.integer(as.character(time_idx))]
  merra2_long <- merge(merra2_long, ym_lookup, by = "time_idx", all.x = TRUE)
  merra2_long[, time_idx := NULL]
  setkey(merra2_long, grid_id, year, month)
}

# --- 5C. Combine Daymet Long + MERRA-2 Long + Static Predictors ---
message("[", Sys.time(), "] Merging Long Daymet + Long MERRA-2...")
if (!is.null(daymet_long) && !is.null(merra2_long)) {
  panel_dt <- merge(merra2_long, daymet_long, by = c("grid_id", "year", "month"), all = TRUE)
  rm(daymet_long, merra2_long); gc()
} else if (!is.null(merra2_long)) {
  panel_dt <- merra2_long
  rm(merra2_long); gc()
} else {
  panel_dt = daymet_long
  rm(daymet_long); gc()
}

message("[", Sys.time(), "] Joining Static Master attributes onto Long Panel...")
setkey(panel_dt, grid_id)
setkey(static_dt, grid_id)
panel_dt <- merge(static_dt, panel_dt, by = "grid_id", all.y = TRUE)

# Reorder columns cleanly: identification, coordinates, dynamic vars, static vars
front_cols <- intersect(c("grid_id", "year", "month", "lon", "lat", "x_5070", "y_5070"), names(panel_dt))
other_cols <- setdiff(names(panel_dt), front_cols)
setcolorder(panel_dt, c(front_cols, other_cols))

message("[", Sys.time(), "] Final Long Panel Dimensions: ", 
        format(nrow(panel_dt), big.mark = ","), " rows x ", ncol(panel_dt), " columns!")

# Write Long Panel Outputs
if (requireNamespace("arrow", quietly = TRUE)) {
  message("[", Sys.time(), "] Writing Long Panel Parquet (Fast & Compressed)...")
  arrow::write_parquet(panel_dt, out_long_parquet)
}

message("[", Sys.time(), "] Writing Long Panel CSV (warning: file is large)...")
fwrite(panel_dt, out_long_csv)

message("=========================================================")
message("[", Sys.time(), "] Pipeline Complete! All outputs saved to:")
message(output_dir)
