# =============================================================================
# Mapbox isochrones from a coarser origin grid (500 m or 1 km)
# =============================================================================
# The coarse grid is the 100 m grid (outputs/results/grid_results_100m.gpkg,
# square cells in EPSG:3857) grouped into square blocks: 5 x 5 cells for the
# 500 m grid, 10 x 10 cells for the 1 km grid. One origin per block; walking / cycling / driving isochrones at 5, 10 and 15 minutes, pulled
# with the same mapboxapi::mb_isochrone() call the app uses.
#
# The origin of a block is the centroid of the 100 m cell closest to the block
# centre, so every origin is a point of the existing 100 m grid (never in the
# bay or outside the city, where a block centre can fall).
#
# One Mapbox request returns all three travel times, so this is
# (number of blocks) x 3 requests.
#
# Writes, with <grid> = 500m or 1km:
#   outputs/isochrones/grid_<grid>.gpkg            one polygon per block
#   outputs/isochrones/grid_100m_to_<grid>.csv     100 m cell_id -> block cell_id
#   outputs/isochrones/sf_isochrones_<grid>.gpkg   same columns as the 100 m file
#   data/intermediate/isochrones_<grid>/           one file per mode (checkpoints)
#
# Run from the repository root, with the grid as the argument:
#   Rscript code/prep/02_precompute_isochrones_coarse_grid.R 500m
#   Rscript code/prep/02_precompute_isochrones_coarse_grid.R 1km
# Needs MAPBOX_TOKEN in .env.

library(sf)
library(dplyr)
library(readr)
library(glue)
library(mapboxapi)
library(tictoc)

readRenviron(".env")
mapbox_token <- Sys.getenv("MAPBOX_TOKEN")

grid_100m_file  <- "outputs/results/grid_results_100m.gpkg"
out_dir         <- "outputs/isochrones"

# Which coarse grid to build: "500m" or "1km" (set by hand when running
# interactively)
grid_label <- commandArgs(trailingOnly = TRUE)[1]

# Width of a block, in 100 m cells
block_n_cells <- c("500m" = 5, "1km" = 10)[[grid_label]]

checkpoint_dir <- glue("data/intermediate/isochrones_{grid_label}")
dir.create(checkpoint_dir, showWarnings = FALSE)

modes         <- c("walking", "cycling", "driving")
times_min     <- c(5, 10, 15)
cell_size     <- 100   # EPSG:3857 units, the CRS the 100 m grid was built in

# =============================================================================
# 1. Build the coarse grid from the 100 m grid
# =============================================================================

grid_100m <- st_read(grid_100m_file, quiet = TRUE)

# Centroid of every 100 m cell, in the CRS of the grid lattice
centroids_3857 <- grid_100m |>
  select(cell_id) |>
  st_transform(3857) |>
  st_centroid()
centroid_xy <- st_coordinates(centroids_3857)

# Column and row of every 100 m cell in the lattice, counted from the
# south-west corner
x_min <- min(centroid_xy[, "X"])
y_min <- min(centroid_xy[, "Y"])
cells_100m <- tibble(
  cell_id_100m = centroids_3857$cell_id,
  x            = centroid_xy[, "X"],
  y            = centroid_xy[, "Y"],
  column_100m  = round((centroid_xy[, "X"] - x_min) / cell_size),
  row_100m     = round((centroid_xy[, "Y"] - y_min) / cell_size)
)

# The block of every 100 m cell, and the centre of that block
cells_100m <- cells_100m |>
  mutate(
    block_column = column_100m %/% block_n_cells,
    block_row   = row_100m %/% block_n_cells,
    block_x     = x_min + (block_column * block_n_cells + (block_n_cells - 1) / 2) * cell_size,
    block_y     = y_min + (block_row * block_n_cells + (block_n_cells - 1) / 2) * cell_size,
    dist_to_block_centre = sqrt((x - block_x)^2 + (y - block_y)^2)
  )

# Number the blocks (south to north, west to east)
blocks <- cells_100m |>
  distinct(block_column, block_row, block_x, block_y) |>
  arrange(block_row, block_column) |>
  mutate(cell_id = row_number())
cells_100m <- cells_100m |>
  left_join(blocks, by = c("block_column", "block_row", "block_x", "block_y"))

# Origin of each block: its 100 m cell closest to the block centre
origins <- cells_100m |>
  group_by(cell_id) |>
  slice_min(dist_to_block_centre, n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(cell_id, origin_cell_id_100m = cell_id_100m, x, y) |>
  st_as_sf(coords = c("x", "y"), crs = 3857) |>
  st_transform(4326)
origin_lonlat <- st_coordinates(origins)
origins <- origins |>
  mutate(
    lon = origin_lonlat[, "X"],
    lat = origin_lonlat[, "Y"]
  )

# Number of 100 m cells in each block (fewer along the coast)
block_sizes <- cells_100m |>
  count(cell_id, name = "n_cells_100m")

# Block polygons: a square around each block centre
half_block <- block_n_cells * cell_size / 2
block_squares <- blocks |>
  st_as_sf(coords = c("block_x", "block_y"), crs = 3857) |>
  st_buffer(half_block, endCapStyle = "SQUARE") |>
  st_transform(4326)
grid_coarse <- block_squares |>
  left_join(block_sizes, by = "cell_id") |>
  left_join(st_drop_geometry(origins), by = "cell_id") |>
  select(cell_id, lon, lat, origin_cell_id_100m, n_cells_100m)

st_write(grid_coarse, file.path(out_dir, glue("grid_{grid_label}.gpkg")), delete_dsn = TRUE, quiet = TRUE)
cells_100m |>
  select(cell_id_100m, cell_id) |>
  setNames(c("cell_id_100m", glue("cell_id_{grid_label}"))) |>
  write_csv(file.path(out_dir, glue("grid_100m_to_{grid_label}.csv")))

message(glue("{nrow(origins)} origins on the {grid_label} grid; {nrow(origins) * length(modes)} Mapbox requests"))

# =============================================================================
# 2. Pull the isochrones, one mode at a time
# =============================================================================

# The isochrones of one origin and one mode (three rows: 5, 10, 15 min), or
# NULL when Mapbox fails three times in a row. This is the one place a
# tryCatch is warranted: a single dropped request should not end the run.
pull_isochrones <- function(origin, mode) {
  for (attempt in 1:3) {
    iso <- tryCatch(
      mb_isochrone(origin, profile = mode, time = times_min, access_token = mapbox_token),
      error = function(e) {
        message(glue("  cell {origin$cell_id} {mode} attempt {attempt}: {conditionMessage(e)}"))
        NULL
      }
    )
    if (!is.null(iso)) return(iso)
    Sys.sleep(5 * attempt)
  }
  NULL
}

for (mode in modes) {
  checkpoint_file <- file.path(checkpoint_dir, glue("isochrones_{grid_label}_{mode}.gpkg"))
  # A mode finished by an earlier run is not pulled again
  if (file.exists(checkpoint_file)) next

  tic(glue("{mode}: {nrow(origins)} origins"))
  mode_isochrones <- vector("list", nrow(origins))
  for (origin_row in seq_len(nrow(origins))) {
    origin <- origins[origin_row, ]
    iso <- pull_isochrones(origin, mode)
    if (!is.null(iso)) {
      mode_isochrones[[origin_row]] <- iso |>
        transmute(
          cell_id  = origin$cell_id,
          lon      = origin$lon,
          lat      = origin$lat,
          mode     = mode,
          time_min = as.integer(time)
        )
    }
    # Stay under Mapbox's 300 requests per minute
    Sys.sleep(0.25)
    if (origin_row %% 100 == 0) message(glue("  {mode}: {origin_row} of {nrow(origins)}"))
  }
  toc()

  bind_rows(mode_isochrones) |>
    st_write(checkpoint_file, delete_dsn = TRUE, quiet = TRUE)
}

# =============================================================================
# 3. Combine the modes into one file and report what is missing
# =============================================================================

isochrones_coarse <- file.path(checkpoint_dir, glue("isochrones_{grid_label}_{modes}.gpkg")) |>
  lapply(st_read, quiet = TRUE) |>
  bind_rows()

st_write(
  isochrones_coarse,
  file.path(out_dir, glue("sf_isochrones_{grid_label}.gpkg")),
  layer = glue("sf_isochrones_{grid_label}"),
  delete_dsn = TRUE,
  quiet = TRUE
)

# Rows per mode and travel time; each should equal the number of origins
isochrones_coarse |>
  st_drop_geometry() |>
  count(mode, time_min) |>
  mutate(n_missing = nrow(origins) - n) |>
  print()
