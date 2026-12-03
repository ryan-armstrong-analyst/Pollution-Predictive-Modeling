library(terra)
library(data.table)

# ==============================================================================
# MERRA-2 Monthly Aerosol Diagnostics -> CONUS 5 km grid (Point Optimized, Debugged)
# Years: 2010-2019
# Extraction Method: Direct Point Extraction at Centroids
# Collection: M2TMNXAER (tavgM_2d_aer_Nx)
# Variables:
#   TOTEXTTAU  = Total Aerosol Extinction AOT [550 nm]
#   SO2SMASS   = Surface SO2 mass
#   SO4SMASS   = Surface Sulfate mass
#   BCSMASS    = Surface Black Carbon mass
#   OCSMASS    = Surface Organic Carbon mass
#   DUSMASS25  = Surface Dust (< 2.5 um) mass
#   SSSMASS25  = Surface Sea Salt (< 2.5 um) mass
#
# Notes:
# - Reads each monthly NetCDF file separately, then stacks them safely.
# - Avoids rast(nc_files, subds=var), which can behave unexpectedly for NetCDF SDS.
# - Adds QA checks for file count, subdataset presence, layer stats, and suspicious all-zero outputs.
# ==============================================================================

# ------------------------------------------------------------------------------
# Input files & folders
# ------------------------------------------------------------------------------
grid_file <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/CONUS_5km_Grid/conus_5km_grid_polygons_5070.gpkg"
centroid_csv <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/CONUS_5km_Grid/conus_5km_grid_centroids_5070_attributes.csv"

merra2_folder <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/M2TMNXAER_5.12.4-20261130_184027"

output_folder <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/MERRA2_Monthly_2010_2019_5km_Summaries"
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

out_csv          <- file.path(output_folder, "merra2_monthly_2010_2019_5km_summary.csv")
out_parquet      <- file.path(output_folder, "merra2_monthly_2010_2019_5km_summary.parquet")
out_missing_csv  <- file.path(output_folder, "merra2_monthly_2010_2019_missingness_summary.csv")
out_diag_csv     <- file.path(output_folder, "merra2_monthly_2010_2019_missingness_diagnostic.csv")
out_diag_parquet <- file.path(output_folder, "merra2_monthly_2010_2019_missingness_diagnostic.parquet")
out_map_gpkg     <- file.path(output_folder, "merra2_monthly_2010_2019_missingness_map.gpkg")

years <- 2010:2019

core_vars <- c(
  "TOTEXTTAU",
  "SO2SMASS",
  "SO4SMASS",
  "BCSMASS",
  "OCSMASS",
  "DUSMASS25",
  "SSSMASS25"
)

write_map_gpkg <- TRUE

# ------------------------------------------------------------------------------
# Prepare centroid attributes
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

# Create lon/lat point geometry for direct extraction from MERRA-2 native grid
cent_pts <- vect(cent_dt, geom = c("lon", "lat"), crs = "OGC:CRS84")

# ------------------------------------------------------------------------------
# Initialize output table
# ------------------------------------------------------------------------------
summary_dt <- data.table(grid_id = cent_dt$grid_id)

# ------------------------------------------------------------------------------
# Helper: safe annual summaries
# ------------------------------------------------------------------------------
safe_rowmin <- function(dt) {
  m <- as.matrix(dt)
  out <- apply(m, 1, function(x) {
    if (all(is.na(x))) return(NA_real_)
    min(x, na.rm = TRUE)
  })
  out
}

safe_rowmax <- function(dt) {
  m <- as.matrix(dt)
  out <- apply(m, 1, function(x) {
    if (all(is.na(x))) return(NA_real_)
    max(x, na.rm = TRUE)
  })
  out
}

safe_rowmean <- function(dt) {
  m <- as.matrix(dt)
  out <- rowMeans(m, na.rm = TRUE)
  out[apply(is.na(m), 1, all)] <- NA_real_
  out
}

# ------------------------------------------------------------------------------
# Probe one sample file for subdataset availability
# ------------------------------------------------------------------------------
message("[", Sys.time(), "] Probing MERRA-2 subdatasets from a sample file...")
sample_nc <- sort(list.files(merra2_folder, pattern = "\\.nc4$", full.names = TRUE))[1]

if (is.na(sample_nc) || !file.exists(sample_nc)) {
  stop("No .nc4 files found in: ", merra2_folder)
}

sample_sds <- sds(sample_nc)
sample_vars <- names(sample_sds)

missing_requested_vars <- setdiff(core_vars, sample_vars)
if (length(missing_requested_vars) > 0) {
  stop(
    "The following requested MERRA-2 subdataset(s) were not found in the sample file: ",
    paste(missing_requested_vars, collapse = ", ")
  )
}

message("[", Sys.time(), "] Requested variables verified in sample file.")

# ------------------------------------------------------------------------------
# Process each year
# ------------------------------------------------------------------------------
for (yr in years) {
  
  message("=========================================================")
  message("[", Sys.time(), "] Processing year: ", yr)
  
  file_pattern <- paste0("^MERRA2_.*\\.tavgM_2d_aer_Nx\\.", yr, sprintf("%02d", 1:12), "\\.nc4$")
  nc_files <- sort(list.files(merra2_folder, pattern = paste0("^MERRA2_.*\\.tavgM_2d_aer_Nx\\.", yr), full.names = TRUE))
  
  if (length(nc_files) == 0) {
    warning("No MERRA-2 _aer_Nx files found in '", merra2_folder, "' for year: ", yr)
    next
  }
  
  message("[", Sys.time(), "] Found ", length(nc_files), " NetCDF file(s) for year ", yr)
  print(basename(nc_files))
  
  if (length(nc_files) != 12) {
    warning(
      "Expected 12 monthly NetCDF files for year ", yr,
      ", but found ", length(nc_files), ". Continuing, but check file completeness."
    )
  }
  
  # --------------------------------------------------------------------------
  # Process each requested variable
  # --------------------------------------------------------------------------
  for (var in core_vars) {
    message("[", Sys.time(), "] --- Extracting variable: ", var)
    
    r <- tryCatch({
      r_list <- lapply(nc_files, function(ff) {
        rr <- rast(ff, subds = var)
        
        if (is.na(crs(rr)) || crs(rr) == "") {
          crs(rr) <- "OGC:CRS84"
        }
        
        rr
      })
      
      rr <- rast(r_list)
      
      # Force clean month names based on file order
      names(rr) <- sprintf("merra2_%s_%d_%02d", var, yr, seq_len(nlyr(rr)))
      
      rr
    }, error = function(e) {
      warning(
        "Could not read variable ", var,
        " from files in year ", yr,
        ". Skipping. Error: ", conditionMessage(e)
      )
      return(NULL)
    })
    
    if (is.null(r)) next
    
    # QA on the stack
    message("[", Sys.time(), "] ", var, " stack summary:")
    print(r)
    print(time(r))
    
    qa_stats <- try(global(r[[1]], c("min", "max", "mean"), na.rm = TRUE), silent = TRUE)
    if (!inherits(qa_stats, "try-error")) {
      print(qa_stats)
    }
    
    # Suspicious all-zero check on first layer
    first_vals <- try(values(r[[1]], mat = FALSE), silent = TRUE)
    if (!inherits(first_vals, "try-error")) {
      if (all(!is.na(first_vals)) && max(abs(first_vals), na.rm = TRUE) == 0) {
        warning("First layer for ", var, " in year ", yr, " appears to be all zeros.")
      }
    }
    
    # Extract to centroids
    ext_dt <- tryCatch({
      as.data.table(extract(r, cent_pts, ID = FALSE))
    }, error = function(e) {
      warning(
        "Extraction failed for variable ", var,
        " in year ", yr,
        ". Skipping. Error: ", conditionMessage(e)
      )
      return(NULL)
    })
    
    if (is.null(ext_dt)) next
    
    if (nrow(ext_dt) != nrow(summary_dt)) {
      warning(
        "Extracted row count (", nrow(ext_dt), ") does not match grid row count (",
        nrow(summary_dt), ") for variable ", var, " in year ", yr, ". Skipping."
      )
      next
    }
    
    if (ncol(ext_dt) != nlyr(r)) {
      warning(
        "Extracted column count (", ncol(ext_dt), ") does not match raster layer count (",
        nlyr(r), ") for variable ", var, " in year ", yr, ". Skipping."
      )
      next
    }
    
    setnames(ext_dt, names(r))
    
    # Quick QA of extracted values
    message("[", Sys.time(), "] Extracted preview for ", var, ", year ", yr, ":")
    print(head(ext_dt[, 1:min(3, ncol(ext_dt)), with = FALSE]))
    
    # Append monthly columns
    summary_dt <- cbind(summary_dt, ext_dt)
    
    # Annual summaries
    var_month_cols <- names(r)
    
    summary_dt[, paste0("merra2_", var, "_annual_mean_", yr) :=
                 safe_rowmean(.SD),
               .SDcols = var_month_cols]
    
    summary_dt[, paste0("merra2_", var, "_annual_min_", yr) :=
                 safe_rowmin(.SD),
               .SDcols = var_month_cols]
    
    summary_dt[, paste0("merra2_", var, "_annual_max_", yr) :=
                 safe_rowmax(.SD),
               .SDcols = var_month_cols]
    
    # Missingness fields
    summary_dt[, paste0("merra2_", var, "_allmonths_missing_", yr) :=
                 rowSums(is.na(.SD)) == length(var_month_cols),
               .SDcols = var_month_cols]
    
    summary_dt[, paste0("merra2_", var, "_pct_months_missing_", yr) :=
                 100 * rowSums(is.na(.SD)) / length(var_month_cols),
               .SDcols = var_month_cols]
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
    
    if (!(miss_col %in% names(summary_dt))) next
    if (!(pctmiss_col %in% names(summary_dt))) next
    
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
# Optional map layer
# ------------------------------------------------------------------------------
if (write_map_gpkg) {
  message("[", Sys.time(), "] Building map layer...")
  grid <- vect(grid_file)
  grid_map <- merge(grid, diag_dt, by = "grid_id", all.x = TRUE)
  
  message("[", Sys.time(), "] Writing map GeoPackage...")
  writeVector(grid_map, out_map_gpkg, overwrite = TRUE)
}

# ------------------------------------------------------------------------------
# Write outputs
# ------------------------------------------------------------------------------
message("[", Sys.time(), "] Writing main summary CSV...")
fwrite(summary_dt, out_csv)

if (requireNamespace("arrow", quietly = TRUE)) {
  message("[", Sys.time(), "] Writing main summary Parquet...")
  arrow::write_parquet(summary_dt, out_parquet)
  
  message("[", Sys.time(), "] Writing diagnostic Parquet...")
  arrow::write_parquet(diag_dt, out_diag_parquet)
} else {
  message("[", Sys.time(), "] Package 'arrow' not installed; skipping Parquet outputs.")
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