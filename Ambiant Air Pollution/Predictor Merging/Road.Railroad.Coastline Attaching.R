library(terra)
library(data.table)

# ==============================================================================
# TIGER Predictor Extraction: Primary Roads, Rails, & Coastline -> CONUS 5 km
# Output: Length in cell (m), Length in adjacent cells (m), Binary Coastline flag
# CRS: EPSG:5070 (Lengths computed in true meters)
# Optimized for high speed and memory safety using fast spatial subsetting
# ==============================================================================

# ------------------------------------------------------------------------------
# Input files & Folders
# ------------------------------------------------------------------------------
grid_file <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/CONUS_5km_Grid/conus_5km_grid_polygons_5070.gpkg"
centroid_csv <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/CONUS_5km_Grid/conus_5km_grid_centroids_5070_attributes.csv"

# TIGER Line Shapefiles
roads_shp <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/tl_2010_us_primaryroads/tl_2010_us_primaryroads.shp"
rails_shp <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/tl_2010_us_rails/tl_2010_us_rails.shp"
coast_shp <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/tl_2026_us_coastline/tl_2026_us_coastline.shp"

# Output directory and files
output_folder <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/TIGER_Infrastructure_5km_Summaries"
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

out_csv          <- file.path(output_folder, "tiger_infrastructure_5km_summary.csv")
out_parquet      <- file.path(output_folder, "tiger_infrastructure_5km_summary.parquet")
out_diag_csv     <- file.path(output_folder, "tiger_infrastructure_5km_diagnostic.csv")
out_diag_parquet <- file.path(output_folder, "tiger_infrastructure_5km_diagnostic.parquet")
out_map_gpkg     <- file.path(output_folder, "tiger_infrastructure_5km_map.gpkg")

# ------------------------------------------------------------------------------
# terra temp settings
# ------------------------------------------------------------------------------
dir.create("C:/temp/terra", recursive = TRUE, showWarnings = FALSE)
terraOptions(
  tempdir = "C:/temp/terra",
  progress = 1
)

# ------------------------------------------------------------------------------
# 1. Read Grid & Centroids
# ------------------------------------------------------------------------------
message("[", Sys.time(), "] Reading 5 km polygon grid...")
grid <- vect(grid_file)
if (!("grid_id" %in% names(grid))) {
  stop("grid_id field not found in grid file.")
}
n_cells <- nrow(grid)
message("[", Sys.time(), "] Grid cell count: ", format(n_cells, big.mark = ","))

# Create template 5 km raster for focal matrix operations
template_rast <- rast(ext(grid), resolution = 5000, crs = crs(grid))
cell_indices <- cellFromXY(template_rast, crds(centroids(grid)))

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
  cent <- centroids(grid)
  xy_5070 <- crds(cent)
  cent_ll <- project(cent, "EPSG:4326")
  xy_ll <- crds(cent_ll)
  cent_dt <- data.table(
    grid_id = grid$grid_id,
    x_5070 = xy_5070,
    y_5070 = xy_5070,
    lon    = xy_ll,
    lat    = xy_ll
  )
}

# Base summary table
summary_dt <- data.table(grid_id = grid$grid_id)

# ==============================================================================
# Helper Function: Compute Length in Cell & Adjacent Cells (Fast Bracket Method)
# ==============================================================================
calc_line_metrics <- function(line_path, prefix, grid_vec, template_r, cell_idx) {
  message("---------------------------------------------------------")
  message("[", Sys.time(), "] Processing: ", prefix)
  
  if (!file.exists(line_path)) {
    warning("File not found: ", line_path, ". Populating with 0.")
    dt_out <- data.table(
      c1 = numeric(nrow(grid_vec)),
      c2 = numeric(nrow(grid_vec))
    )
    setnames(dt_out, c(paste0(prefix, "_length_m"), paste0(prefix, "_adjacent_length_m")))
    return(dt_out)
  }
  
  # Read and reproject lines to EPSG:5070 (true meters)
  message("[", Sys.time(), "] Reading line vector...")
  lines <- vect(line_path)
  
  if (crs(lines) != crs(grid_vec)) {
    message("[", Sys.time(), "] Projecting line vector to EPSG:5070...")
    lines <- project(lines, crs(grid_vec))
  }
  
  # Crop lines to CONUS grid bounding box to eliminate outside features
  message("[", Sys.time(), "] Cropping lines to grid extent...")
  lines <- crop(lines, ext(grid_vec))
  
  # 1. Fast Spatial Subsetting via Bracket Selector (uses STRtree C++ spatial indexing)
  # This returns ONLY the grid polygons that overlap/intersect the line elements
  message("[", Sys.time(), "] Identifying active grid cells using fast indexing...")
  active_grid <- grid_vec[lines, ] # Fast subsetting: returns SpatVector of intersecting cells
  
  candidate_ids <- active_grid$grid_id
  message("[", Sys.time(), "] Active cells with lines: ", length(candidate_ids), 
          " (", round(100 * length(candidate_ids) / nrow(grid_vec), 2), "%)")
  
  # Initialize zero vectors
  cell_lengths <- numeric(nrow(grid_vec))
  
  if (length(candidate_ids) > 0) {
    message("[", Sys.time(), "] Computing exact vector intersections for active subset...")
    
    # Intersect only the active subset of grid cells with the unaggregated lines
    # (By keeping lines individual, spatial intersection runs in seconds instead of hours)
    clipped_lines <- intersect(lines, active_grid)
    
    # Calculate lengths of each clipped line segment in meters
    clipped_lines$len_m <- perim(clipped_lines)
    
    # Fast aggregation by grid_id using data.table
    dt_len <- as.data.table(values(clipped_lines)[, c("grid_id", "len_m")])
    dt_sum <- dt_len[, .(total_len = sum(len_m, na.rm = TRUE)), by = grid_id]
    
    # Map the summed values back to the original grid index positions
    match_pos <- match(dt_sum$grid_id, grid_vec$grid_id)
    cell_lengths[match_pos] <- dt_sum$total_len
  }
  
  # 2. Method 1: Sub-second Adjacent Sum via terra::focal (Queen's 3x3)
  message("[", Sys.time(), "] Calculating 8-neighbor adjacent sums via focal matrix...")
  r_len <- template_r
  r_len[cell_idx] <- cell_lengths
  
  # 3x3 Queen neighborhood weights matrix (summing neighbors)
  #  1 1 1
  #  1 0 1  <-- center is 0 so it only sums the 8 neighbors!
  #  1 1 1
  w_queen <- matrix(c(1, 1, 1,
                      1, 0, 1,
                      1, 1, 1), nrow = 3, ncol = 3)
  
  r_adjacent <- focal(r_len, w = w_queen, fun = sum, na.rm = TRUE)
  adjacent_lengths <- r_adjacent[cell_idx]
  adjacent_lengths[is.na(adjacent_lengths)] <- 0
  
  # Assemble result
  res_dt <- data.table(
    c1 = round(cell_lengths, 2),
    c2 = round(adjacent_lengths, 2)
  )
  setnames(res_dt, c(paste0(prefix, "_length_m"), paste0(prefix, "_adjacent_length_m")))
  
  return(res_dt)
}

# ------------------------------------------------------------------------------
# 2. Process Primary Roads & Railroads
# ------------------------------------------------------------------------------
roads_dt <- calc_line_metrics(roads_shp, "primary_road", grid, template_rast, cell_indices)
rails_dt <- calc_line_metrics(rails_shp, "rail", grid, template_rast, cell_indices)

summary_dt <- cbind(summary_dt, roads_dt, rails_dt)

# ------------------------------------------------------------------------------
# 3. Process Coastline (Binary Indicator)
# ------------------------------------------------------------------------------
message("---------------------------------------------------------")
message("[", Sys.time(), "] Processing Coastline binary indicator...")

if (file.exists(coast_shp)) {
  coast <- vect(coast_shp)
  if (crs(coast) != crs(grid)) {
    message("[", Sys.time(), "] Projecting coastline to EPSG:5070...")
    coast <- project(coast, crs(grid))
  }
  
  # Crop to grid extent
  coast <- crop(coast, ext(grid))
  
  # Fast, index-based bracket selection for coastline
  message("[", Sys.time(), "] Identifying cells intersecting coastline...")
  coast_cells <- grid[coast, ]
  coast_hits_ids <- coast_cells$grid_id
  
  summary_dt[, is_coastline := 0L]
  summary_dt[grid_id %in% coast_hits_ids, is_coastline := 1L]
  message("[", Sys.time(), "] Coastline cells: ", length(coast_hits_ids), 
          " (", round(100 * length(coast_hits_ids) / n_cells, 2), "%)")
} else {
  warning("Coastline file not found: ", coast_shp)
  summary_dt[, is_coastline := 0L]
}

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
message("[", Sys.time(), "] Complete! Summary stats:")
print(summary_dt[, .(
  cells_with_roads = sum(primary_road_length_m > 0),
  mean_road_len_km = round(mean(primary_road_length_m) / 1000, 3),
  cells_with_rails = sum(rail_length_m > 0),
  mean_rail_len_km = round(mean(rail_length_m) / 1000, 3),
  coastline_cells  = sum(is_coastline == 1)
)])
message("[", Sys.time(), "] Script execution completed.")
