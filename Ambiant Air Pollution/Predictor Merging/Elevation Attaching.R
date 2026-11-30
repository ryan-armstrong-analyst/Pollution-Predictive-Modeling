library(terra)
library(data.table)

# ==============================================================================
# LANDFIRE Elevation & TPI Extraction -> CONUS 5 km Grid
# Variables: 
#   - elev_m: Mean elevation (meters) in each 5 km cell
#   - elev_adjacent_mean_m: Mean elevation of the 8 surrounding neighboring cells
#   - tpi_5km_m: Topographic Position Index (elev_m - elev_adjacent_mean_m)
# CRS: EPSG:5070 (Native LANDFIRE and CONUS Grid match perfectly)
# Optimized with a 2-step aggregation method to bypass the 30m direct resample bottleneck.
# ==============================================================================

# ------------------------------------------------------------------------------
# Input files & Folders
# ------------------------------------------------------------------------------
grid_file <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/CONUS_5km_Grid/conus_5km_grid_polygons_5070.gpkg"
centroid_csv <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/CONUS_5km_Grid/conus_5km_grid_centroids_5070_attributes.csv"

# LANDFIRE Elevation 30m GeoTIFF
elev_tif <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/LF2020_Elev_CONUS/LF2020_Elev_CONUS/Tif/LF2020_Elev_CONUS.tif"

# Output directory and files
output_folder <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/LANDFIRE_Elevation_5km_Summaries"
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

out_csv          <- file.path(output_folder, "landfire_elevation_5km_summary.csv")
out_parquet      <- file.path(output_folder, "landfire_elevation_5km_summary.parquet")
out_diag_csv     <- file.path(output_folder, "landfire_elevation_5km_diagnostic.csv")
out_diag_parquet <- file.path(output_folder, "landfire_elevation_5km_diagnostic.parquet")
out_map_gpkg     <- file.path(output_folder, "landfire_elevation_5km_map.gpkg")

# ------------------------------------------------------------------------------
# terra settings
# ------------------------------------------------------------------------------
dir.create("C:/temp/terra", recursive = TRUE, showWarnings = FALSE)
terraOptions(
  tempdir = "C:/temp/terra",
  progress = 1
)

# ------------------------------------------------------------------------------
# 1. Read Grid & Template Setup
# ------------------------------------------------------------------------------
message("[", Sys.time(), "] Reading 5 km polygon grid...")
grid <- vect(grid_file)
if (!("grid_id" %in% names(grid))) {
  stop("grid_id field not found in grid file.")
}
n_cells <- nrow(grid)
message("[", Sys.time(), "] Grid cell count: ", format(n_cells, big.mark = ","))

# Create template 5 km raster aligned to the CONUS grid
template_rast <- rast(ext(grid), resolution = 5000, crs = crs(grid))
grid_centroids <- centroids(grid)
cell_indices <- cellFromXY(template_rast, crds(grid_centroids))

# Load or derive centroids
message("[", Sys.time(), "] Preparing centroid attributes...")
if (file.exists(centroid_csv)) {
  cent_dt <- fread(centroid_csv)
  needed_cent_fields <- c("grid_id", "x_5070", "y_5070", "lon", "lat")
  missing_cent_fields <- setdiff(needed_cent_fields, names(cent_dt))
  if (length(missing_cent_fields) > 0) {
    stop("Centroid CSV missing field(s): ", paste(missing_cent_fields, collapse = ", "))
  }
  cent_dt <- cent_dt[, ..needed_cent_fields]
} else {
  xy_5070 <- crds(grid_centroids)
  cent_ll <- project(grid_centroids, "EPSG:4326")
  xy_ll <- crds(cent_ll)
  cent_dt <- data.table(
    grid_id = grid$grid_id,
    x_5070 = xy_5070[, 1],
    y_5070 = xy_5070[, 2],
    lon    = xy_ll[, 1],
    lat    = xy_ll[, 2]
  )
}

# ------------------------------------------------------------------------------
# 2. Resample 30 m Elevation to 5 km Template (Optimized Two-Step Method)
# ------------------------------------------------------------------------------
if (!file.exists(elev_tif)) {
  stop("Elevation GeoTIFF not found: ", elev_tif)
}

message("[", Sys.time(), "] Loading LANDFIRE elevation raster...")
r_elev_30m <- rast(elev_tif)

# Step 2a: Aggregate 30m -> 3km (Factor of 100) using block-averaging (Extremely Fast!)
message("[", Sys.time(), "] Step 1/2: Aggregating 30m raster to 3km grid...")
r_elev_3km <- aggregate(r_elev_30m, fact = 100, fun = "mean")

# Step 2b: Resample 3km -> 5km target grid to align perfectly (Extremely Fast!)
message("[", Sys.time(), "] Step 2/2: Resampling 3km raster to exact 5km target grid...")
r_elev_5km <- resample(r_elev_3km, template_rast, method = "bilinear")

# ------------------------------------------------------------------------------
# 3. Calculate 8-Neighbor Focal Mean and Topographic Position Index (TPI)
# ------------------------------------------------------------------------------
message("[", Sys.time(), "] Computing 8-neighbor adjacent mean elevation and TPI...")

# 3x3 Queen weights matrix: center is 0, outer 8 cells are 1/8 so fun=sum gives exact mean
w_adjacent_mean <- matrix(c(1/8, 1/8, 1/8,
                            1/8,   0, 1/8,
                            1/8, 1/8, 1/8), nrow = 3, ncol = 3)

# Focal calculation: Mean of the 8 surrounding cells
r_adjacent_mean <- focal(r_elev_5km, w = w_adjacent_mean, fun = sum, na.rm = TRUE)

# TPI: Difference between cell elevation and the surrounding neighborhood mean
r_tpi <- r_elev_5km - r_adjacent_mean

# Extract values at each grid cell centroid
elev_vals          <- r_elev_5km[cell_indices][, 1]
adjacent_mean_vals <- r_adjacent_mean[cell_indices][, 1]
tpi_vals           <- r_tpi[cell_indices][, 1]

# Build summary data.table
summary_dt <- data.table(
  grid_id              = grid$grid_id,
  elev_m               = round(elev_vals, 2),
  elev_adjacent_mean_m = round(adjacent_mean_vals, 2),
  tpi_5km_m            = round(tpi_vals, 2)
)

# Replace any boundary NAs if present with 0 or cell elevation
summary_dt[is.na(tpi_5km_m), tpi_5km_m := 0]
summary_dt[is.na(elev_adjacent_mean_m), elev_adjacent_mean_m := elev_m]

# ------------------------------------------------------------------------------
# 4. Diagnostic & Output Tables
# ------------------------------------------------------------------------------
message("---------------------------------------------------------")
message("[", Sys.time(), "] Merging with centroid attributes...")
diag_dt <- merge(cent_dt, summary_dt, by = "grid_id", all.x = TRUE, sort = FALSE)

message("[", Sys.time(), "] Writing main summary CSV...")
fwrite(summary_dt, out_csv)

if (requireNamespace("arrow", quietly = TRUE)) {
  message("[", Sys.time(), "] Writing main summary Parquet...")
  arrow::write_parquet(summary_dt, out_parquet)
  message("[", Sys.time(), "] Writing diagnostic Parquet...")
  arrow::write_parquet(diag_dt, out_diag_parquet)
}

message("[", Sys.time(), "] Writing diagnostic CSV...")
fwrite(diag_dt, out_diag_csv)

message("[", Sys.time(), "] Writing GeoPackage map layer...")
grid_map <- grid
grid_map <- merge(grid_map, diag_dt, by = "grid_id", all.x = TRUE)
writeVector(grid_map, out_map_gpkg, overwrite = TRUE)

# ------------------------------------------------------------------------------
# Summary Table for Console
# ------------------------------------------------------------------------------
message("=========================================================")
message("[", Sys.time(), "] Complete! Elevation Summary Stats:")
print(summary_dt[, .(
  min_elev_m  = min(elev_m, na.rm = TRUE),
  mean_elev_m = round(mean(elev_m, na.rm = TRUE), 1),
  max_elev_m  = max(elev_m, na.rm = TRUE),
  min_tpi_m   = min(tpi_5km_m, na.rm = TRUE),
  mean_tpi_m  = round(mean(tpi_5km_m, na.rm = TRUE), 2),
  max_tpi_m   = max(tpi_5km_m, na.rm = TRUE)
)])
message("[", Sys.time(), "] Elevation and TPI pipeline finished successfully.")
