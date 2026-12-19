# =============================================================================
# Per-cell metric layers for the 100 m, 500 m and 1 km grids
# =============================================================================
# The app and the reference scores (03_compute_isochrone_reference.R) read
# three files per grid, all in outputs/results/:
#   grid_results_<grid>.gpkg       one polygon per cell with its metrics
#   gbif_cell_species_<grid>.rds   one row per cell x species (cell_id, species, class)
#   muni_route_cells_<grid>.rds    one row per cell x Muni route (cell_id, route_id)
#
# 100 m: the GBIF columns of the existing grid file and the species lookup are
# rebuilt from the current GBIF parquet (all institutions). Every other column
# is left as it is.
#
# 500 m and 1 km: each cell is a block of 100 m cells (5 x 5 or 10 x 10, see
# 02_precompute_isochrones_coarse_grid.R), so its metrics are the 100 m metrics
# added up or area-averaged over the block. The polygon of a coarse cell is the
# union of its 100 m cells, so it follows the coast like the 100 m grid does.
#
# The two .rds lookups stay .rds because the app reads them with readRDS() and
# checks their "iso_metric_definition_version" attribute.
#
# Run from the repository root.

library(sf)
library(dplyr)
library(readr)
library(arrow)
library(glue)
library(tictoc)

source("code/iso_metric_definitions.R")

gbif_parquet <- "data/output/gbif_census_ndvi_anno.parquet"
results_dir  <- "outputs/results"
iso_dir      <- "outputs/isochrones"

# Richness columns of a grid file, from a cell x species lookup: one row per
# cell with the number of species of each group recorded in it.
count_species_per_cell <- function(cell_species) {
  cell_species |>
    group_by(cell_id) |>
    summarise(
      n_species = n_distinct(species),
      n_birds   = n_distinct(species[class == "Aves"]),
      n_mammals = n_distinct(species[class == "Mammalia"]),
      n_plants  = n_distinct(species[class %in% ISO_PLANT_CLASSES])
    )
}

# =============================================================================
# 1. 100 m grid: GBIF columns from the current parquet
# =============================================================================

grid_100m <- st_read(file.path(results_dir, "grid_results_100m.gpkg"), quiet = TRUE)

# GBIF records as points
gbif_points <- read_parquet(
  gbif_parquet,
  col_select = c("species", "class", "decimallongitude", "decimallatitude")
) |>
  st_as_sf(coords = c("decimallongitude", "decimallatitude"), crs = 4326)

# The 100 m cell of every record (records outside the grid are dropped). This
# is the rule of the original grid: it reproduces the stored n_records of all
# 24,182 cells from the iNaturalist-only parquet.
tic("GBIF records to 100 m cells")
gbif_in_cells <- gbif_points |>
  st_join(grid_100m["cell_id"], join = st_within, left = FALSE) |>
  st_drop_geometry()
toc()

# Number of records in each cell (with or without a species name)
records_100m <- gbif_in_cells |>
  count(cell_id, name = "n_records")

# One row per cell x species, for records identified to species
species_100m <- gbif_in_cells |>
  filter(!is.na(species), species != "") |>
  distinct(cell_id, species, class) |>
  as_tibble()

richness_100m <- count_species_per_cell(species_100m)

# Replace the GBIF columns of the grid, keep everything else. Cells without
# records get 0. records_km2 is per nominal 0.01 km2 cell, as in the original.
gbif_columns <- c("n_records", "n_species", "n_birds", "n_mammals", "n_plants", "records_km2")
column_order <- names(grid_100m)
grid_100m <- grid_100m |>
  select(-all_of(gbif_columns)) |>
  left_join(records_100m, by = "cell_id") |>
  left_join(richness_100m, by = "cell_id") |>
  mutate(
    n_records   = coalesce(n_records, 0L),
    n_species   = coalesce(n_species, 0L),
    n_birds     = coalesce(n_birds, 0L),
    n_mammals   = coalesce(n_mammals, 0L),
    n_plants    = coalesce(n_plants, 0L),
    records_km2 = n_records * 100
  ) |>
  select(all_of(column_order))

st_write(
  grid_100m,
  file.path(results_dir, "grid_results_100m.gpkg"),
  layer = "grid_results_100m",
  delete_dsn = TRUE,
  quiet = TRUE
)

attr(species_100m, "iso_metric_definition_version") <- ISO_METRIC_DEFINITION_VERSION
saveRDS(species_100m, file.path(results_dir, "gbif_cell_species_100m.rds"))

message(glue(
  "100m: {sum(grid_100m$n_records)} records, {n_distinct(species_100m$species)} species, ",
  "{nrow(species_100m)} cell x species rows"
))

# =============================================================================
# 2. 500 m and 1 km grids: add up the 100 m cells of each block
# =============================================================================

routes_100m <- readRDS(file.path(results_dir, "muni_route_cells_100m.rds"))

# Area of every 100 m cell, in the CRS used for all metric areas
grid_100m$cell_area_m2 <- as.numeric(st_area(st_transform(grid_100m, ISO_METRIC_CRS)))

for (grid_label in c("500m", "1km")) {
  tic(glue("{grid_label} grid"))

  # The coarse cell of every 100 m cell
  cell_lookup <- read_csv(
    file.path(iso_dir, glue("grid_100m_to_{grid_label}.csv")),
    col_names = c("cell_id_100m", "cell_id"),
    col_types = "ii",
    skip = 1
  )

  # Origin point of every coarse cell
  origins <- st_read(file.path(iso_dir, glue("grid_{grid_label}.gpkg")), quiet = TRUE) |>
    st_drop_geometry() |>
    select(cell_id, lon, lat)

  # Metrics of each coarse cell from its 100 m cells: counts and areas are
  # summed, means are weighted by cell area, the nearest stop is the minimum.
  # The polygon is the union of the 100 m cells, built in the CRS of the grid
  # lattice (EPSG:3857) where neighbouring cells share exact edges.
  grid_coarse <- grid_100m |>
    st_transform(3857) |>
    inner_join(cell_lookup, by = c("cell_id" = "cell_id_100m"), suffix = c("_100m", "")) |>
    group_by(cell_id) |>
    summarise(
      n_cells_100m          = n(),
      n_records             = sum(n_records),
      mean_ndvi             = iso_weighted_mean(mean_ndvi, cell_area_m2),
      gs_area_m2            = sum(gs_area_m2, na.rm = TRUE),
      calenviro_ci_score    = iso_weighted_mean(calenviro_ci_score, cell_area_m2),
      calenviro_traffic_pct = iso_weighted_mean(calenviro_traffic_pct, cell_area_m2),
      sf_ej_score           = iso_weighted_mean(sf_ej_score, cell_area_m2),
      nearest_stop_m        = iso_safe_min(nearest_stop_m),
      n_stops               = sum(n_stops, na.rm = TRUE)
    ) |>
    st_transform(4326)

  # One row per coarse cell x species
  species_coarse <- species_100m |>
    inner_join(cell_lookup, by = c("cell_id" = "cell_id_100m"), suffix = c("_100m", "")) |>
    distinct(cell_id, species, class)

  # One row per coarse cell x Muni route
  routes_coarse <- routes_100m |>
    inner_join(cell_lookup, by = c("cell_id" = "cell_id_100m"), suffix = c("_100m", "")) |>
    distinct(cell_id, route_id)

  # Add the origin point and the richness columns
  grid_coarse <- grid_coarse |>
    left_join(origins, by = "cell_id") |>
    left_join(count_species_per_cell(species_coarse), by = "cell_id") |>
    mutate(
      n_species = coalesce(n_species, 0L),
      n_birds   = coalesce(n_birds, 0L),
      n_mammals = coalesce(n_mammals, 0L),
      n_plants  = coalesce(n_plants, 0L)
    )

  st_write(
    grid_coarse,
    file.path(results_dir, glue("grid_results_{grid_label}.gpkg")),
    layer = glue("grid_results_{grid_label}"),
    delete_dsn = TRUE,
    quiet = TRUE
  )

  attr(species_coarse, "iso_metric_definition_version") <- ISO_METRIC_DEFINITION_VERSION
  saveRDS(species_coarse, file.path(results_dir, glue("gbif_cell_species_{grid_label}.rds")))

  attr(routes_coarse, "iso_metric_definition_version") <- ISO_METRIC_DEFINITION_VERSION
  saveRDS(routes_coarse, file.path(results_dir, glue("muni_route_cells_{grid_label}.rds")))

  toc()
  message(glue(
    "{grid_label}: {nrow(grid_coarse)} cells, {sum(grid_coarse$n_records)} records, ",
    "{nrow(species_coarse)} cell x species rows, {nrow(routes_coarse)} cell x route rows"
  ))
}
