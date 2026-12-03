library(data.table)
library(terra)

# ==============================================================================
# Attach CONUS 5km grid_id + monthly predictors to monthly aggregated
# air pollution monitor files (2010-2019)
#
# For each pollutant CSV:
#   1) read monthly aggregated air pollution data
#   2) detect lon/lat columns
#   3) detect/derive year and month
#   4) assign each monitor-month row to CONUS 5 km grid cell
#   5) merge with monthly predictor panel by grid_id, year, month
#   6) write enriched output
# ==============================================================================

# ------------------------------------------------------------------------------
# Paths
# ------------------------------------------------------------------------------
grid_file <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Predictors/CONUS_5km_Grid/conus_5km_grid_polygons_5070.gpkg"

panel_file <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Clean Air Pollution Data/conus_5km_monthly_panel_2010_2019_long.parquet"

pollution_files <- c(
  "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Monthly Aggregated Air Pollution Data/monthly_42101_2010_2019.csv",
  "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Monthly Aggregated Air Pollution Data/monthly_42401_2010_2019.csv",
  "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Monthly Aggregated Air Pollution Data/monthly_42602_2010_2019.csv",
  "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Monthly Aggregated Air Pollution Data/monthly_44201_2010_2019.csv"
)

output_folder <- "Y:/Ryan Armstrong/Pollution Modeling/Ambiant Air Pollution Data/Input Data/Monthly Aggregated Air Pollution Data/Monthly_With_Grid_And_Predictors"
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

target_years <- 2010:2019

# ------------------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------------------
find_first_col <- function(nms, candidates) {
  idx <- match(tolower(candidates), tolower(nms))
  idx <- idx[!is.na(idx)]
  if (length(idx) == 0) return(NA_character_)
  nms[idx[1]]
}

detect_lon_col <- function(nms) {
  find_first_col(nms, c("longitude", "lon", "site_longitude", "site_lon", "x"))
}

detect_lat_col <- function(nms) {
  find_first_col(nms, c("latitude", "lat", "site_latitude", "site_lat", "y"))
}

detect_year_col <- function(nms) {
  find_first_col(nms, c("year", "Year"))
}

detect_month_col <- function(nms) {
  find_first_col(nms, c("month", "Month"))
}

detect_date_col <- function(nms) {
  find_first_col(nms, c(
    "date_local", "date", "Date", "sample_date", "observation_date",
    "datetime", "date_gmt", "Date.Local", "Date GMT"
  ))
}

# ------------------------------------------------------------------------------
# Read grid
# ------------------------------------------------------------------------------
message("[", Sys.time(), "] Reading CONUS 5 km grid polygons...")
grid <- vect(grid_file)

if (!("grid_id" %in% names(grid))) {
  stop("Grid file does not contain 'grid_id'.")
}

grid_small <- grid[, "grid_id"]

# ------------------------------------------------------------------------------
# Read monthly panel
# ------------------------------------------------------------------------------
message("[", Sys.time(), "] Reading monthly predictor panel...")

if (!requireNamespace("arrow", quietly = TRUE)) {
  stop("Package 'arrow' is required to read the panel parquet file.")
}

panel_dt <- as.data.table(arrow::read_parquet(panel_file))

required_panel_cols <- c("grid_id", "year", "month")
missing_panel_cols <- setdiff(required_panel_cols, names(panel_dt))
if (length(missing_panel_cols) > 0) {
  stop("Panel file is missing required columns: ", paste(missing_panel_cols, collapse = ", "))
}

panel_dt <- panel_dt[year %in% target_years]
setkey(panel_dt, grid_id, year, month)

message("[", Sys.time(), "] Panel loaded: ",
        format(nrow(panel_dt), big.mark = ","), " rows x ", ncol(panel_dt), " columns")

# ------------------------------------------------------------------------------
# Process each monthly pollution file
# ------------------------------------------------------------------------------
for (ff in pollution_files) {
  
  message("=========================================================")
  message("[", Sys.time(), "] Processing file:")
  message(ff)
  
  if (!file.exists(ff)) {
    warning("File not found, skipping: ", ff)
    next
  }
  
  pollutant_code <- sub("^monthly_(\\d+)_2010_2019\\.csv$", "\\1", basename(ff))
  
  out_csv <- file.path(output_folder, paste0("monthly_", pollutant_code, "_2010_2019_with_grid_predictors.csv"))
  out_parquet <- file.path(output_folder, paste0("monthly_", pollutant_code, "_2010_2019_with_grid_predictors.parquet"))
  
  # --------------------------------------------------------------------------
  # Read pollution table
  # --------------------------------------------------------------------------
  message("[", Sys.time(), "] Reading monthly pollution CSV...")
  dt <- fread(ff)
  
  if (nrow(dt) == 0) {
    warning("No rows found in file: ", ff)
    next
  }
  
  dt[, source_file := basename(ff)]
  dt[, monitor_row_id := .I]
  
  # --------------------------------------------------------------------------
  # Detect lon/lat
  # --------------------------------------------------------------------------
  lon_col <- detect_lon_col(names(dt))
  lat_col <- detect_lat_col(names(dt))
  
  if (is.na(lon_col) || is.na(lat_col)) {
    stop(
      "Could not detect longitude/latitude columns in file: ", ff,
      "\nDetected lon_col = ", lon_col,
      "\nDetected lat_col = ", lat_col,
      "\nAvailable columns: ", paste(names(dt), collapse = ", ")
    )
  }
  
  message("[", Sys.time(), "] Using lon column: ", lon_col)
  message("[", Sys.time(), "] Using lat column: ", lat_col)
  
  dt[, (lon_col) := as.numeric(get(lon_col))]
  dt[, (lat_col) := as.numeric(get(lat_col))]
  
  # --------------------------------------------------------------------------
  # Detect/derive year and month
  # --------------------------------------------------------------------------
  year_col <- detect_year_col(names(dt))
  month_col <- detect_month_col(names(dt))
  date_col <- detect_date_col(names(dt))
  
  if (!is.na(year_col) && !is.na(month_col)) {
    message("[", Sys.time(), "] Using existing year/month columns: ", year_col, ", ", month_col)
    dt[, year := as.integer(get(year_col))]
    dt[, month := as.integer(get(month_col))]
  } else if (!is.na(date_col)) {
    message("[", Sys.time(), "] Parsing year/month from date column: ", date_col)
    
    parsed_date <- as.IDate(dt[[date_col]], tryFormats = c(
      "%Y-%m-%d", "%m/%d/%Y", "%m-%d-%Y",
      "%Y/%m/%d", "%d-%b-%y", "%d-%b-%Y"
    ))
    
    if (all(is.na(parsed_date))) {
      stop("Could not parse dates from detected date column: ", date_col, " in file: ", ff)
    }
    
    dt[, year := as.integer(format(parsed_date, "%Y"))]
    dt[, month := as.integer(format(parsed_date, "%m"))]
  } else {
    stop(
      "Could not find usable year/month or date column in file: ", ff,
      "\nAvailable columns: ", paste(names(dt), collapse = ", ")
    )
  }
  
  # Safety filter
  n_before_filter <- nrow(dt)
  dt <- dt[year %in% target_years]
  message("[", Sys.time(), "] Rows before year filter: ", format(n_before_filter, big.mark = ", "))
  message("[", Sys.time(), "] Rows after 2010-2019 filter: ", format(nrow(dt), big.mark = ", "))
  
  if (nrow(dt) == 0) {
    warning("No rows remain after filtering to 2010-2019 for file: ", ff)
    next
  }
  
  # --------------------------------------------------------------------------
  # Keep valid coordinate rows for spatial match
  # --------------------------------------------------------------------------
  dt_valid <- dt[
    !is.na(get(lon_col)) & !is.na(get(lat_col)) &
      get(lon_col) >= -180 & get(lon_col) <= 180 &
      get(lat_col) >= -90 & get(lat_col) <= 90
  ]
  
  message("[", Sys.time(), "] Valid coordinate rows: ",
          format(nrow(dt_valid), big.mark = ","), " / ",
          format(nrow(dt), big.mark = ","))
  
  if (nrow(dt_valid) == 0) {
    warning("No valid coordinate rows found for file: ", ff)
    next
  }
  
  # --------------------------------------------------------------------------
  # Spatially assign grid_id
  # --------------------------------------------------------------------------
  message("[", Sys.time(), "] Converting rows to point geometry...")
  pts <- vect(dt_valid, geom = c(lon_col, lat_col), crs = "EPSG:4326")
  
  message("[", Sys.time(), "] Projecting points to grid CRS...")
  pts_5070 <- project(pts, crs(grid_small))
  
  message("[", Sys.time(), "] Extracting grid_id from 5 km grid...")
  ext <- as.data.table(extract(grid_small, pts_5070))
  
  if (!("grid_id" %in% names(ext))) {
    stop("Spatial extraction did not return 'grid_id'.")
  }
  
  ext[, monitor_row_id := dt_valid$monitor_row_id]
  
  dt <- merge(
    dt,
    ext[, .(monitor_row_id, grid_id)],
    by = "monitor_row_id",
    all.x = TRUE,
    sort = FALSE
  )
  
  # --------------------------------------------------------------------------
  # Merge with monthly predictor panel
  # --------------------------------------------------------------------------
  message("[", Sys.time(), "] Merging predictor panel by grid_id/year/month...")
  setkey(dt, grid_id, year, month)
  
  dt_out <- merge(
    dt,
    panel_dt,
    by = c("grid_id", "year", "month"),
    all.x = TRUE,
    sort = FALSE,
    suffixes = c("", "_panel")
  )
  
  # --------------------------------------------------------------------------
  # Diagnostics
  # --------------------------------------------------------------------------
  n_total <- nrow(dt_out)
  n_with_grid <- dt_out[!is.na(grid_id), .N]
  n_without_grid <- dt_out[is.na(grid_id), .N]
  
  predictor_cols <- setdiff(names(panel_dt), c("grid_id", "year", "month"))
  n_with_predictors <- if (length(predictor_cols) > 0) {
    dt_out[rowSums(!is.na(.SD)) > 0, .N, .SDcols = predictor_cols]
  } else {
    NA_integer_
  }
  
  message("[", Sys.time(), "] Rows total: ", format(n_total, big.mark = ", "))
  message("[", Sys.time(), "] Rows matched to grid_id: ", format(n_with_grid, big.mark = ", "))
  message("[", Sys.time(), "] Rows not matched to grid_id: ", format(n_without_grid, big.mark = ", "))
  message("[", Sys.time(), "] Rows with >=1 matched predictor value: ", format(n_with_predictors, big.mark = ","))
  
  # --------------------------------------------------------------------------
  # Write outputs
  # --------------------------------------------------------------------------
  message("[", Sys.time(), "] Writing CSV...")
  fwrite(dt_out, out_csv)
  
  if (requireNamespace("arrow", quietly = TRUE)) {
    message("[", Sys.time(), "] Writing Parquet...")
    arrow::write_parquet(dt_out, out_parquet)
  }
  
  message("[", Sys.time(), "] Finished file: ", basename(ff))
}

message("=========================================================")
message("[", Sys.time(), "] All monthly pollution files processed.")




