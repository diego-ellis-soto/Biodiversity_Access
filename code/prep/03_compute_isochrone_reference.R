# =============================================================================
# Raw metrics of every precomputed isochrone, for one grid and one travel mode
# =============================================================================
# One row per isochrone (origin cell x travel time) with the same raw metrics
# the app calculates for a user's isochrone. No Mapbox calls: the polygons were
# pulled once and are read from outputs/isochrones/.
#
# The support of an isochrone is the set of grid cells whose centroid (in
# ISO_METRIC_CRS) falls inside the polygon -- the rule in
# code/iso_metric_definitions.R, shared with the app. Everything is then
# counted or averaged over those cells.
#
# This replaces the main loop of 03_compute_isochrone_basi_AUDITED.R (same
# definitions, same column names). It was rewritten because the all-institution
# GBIF data makes the cell x species joins too large for dplyr, and to add the
# counts behind the sample completeness scores.
#
# Run from the repository root, once per mode:
#   Rscript code/prep/03_compute_isochrone_reference.R 100m walking
# then rank the modes together with 04_rank_isochrone_reference.R.
#
# Reads   outputs/isochrones/sf_isochrones_<grid>.gpkg
#         outputs/results/grid_results_<grid>.gpkg
#         outputs/results/gbif_cell_species_<grid>.rds
#         outputs/results/muni_route_cells_<grid>.rds
# Writes  data/intermediate/isochrone_reference/raw_<grid>_<mode>.parquet

library(sf)
library(dplyr)
library(tidyr)
library(glue)
library(duckdb)
library(tictoc)

source("code/iso_metric_definitions.R")

# Grid ("100m", "500m" or "1km") and mode ("walking", "cycling" or "driving");
# set by hand when running interactively
grid_label <- commandArgs(trailingOnly = TRUE)[1]
travel_mode <- commandArgs(trailingOnly = TRUE)[2]

results_dir <- "outputs/results"
out_dir     <- "data/intermediate/isochrone_reference"
dir.create(out_dir, showWarnings = FALSE)

# =============================================================================
# 1. Load the isochrones, the grid and the cell lookups
# =============================================================================

tic("read isochrones")
isochrones <- st_read(
  glue("outputs/isochrones/sf_isochrones_{grid_label}.gpkg"),
  query = glue("SELECT * FROM sf_isochrones_{grid_label} WHERE mode = '{travel_mode}'"),
  quiet = TRUE
) |>
  st_make_valid() |>
  st_transform(ISO_METRIC_CRS)
toc()

grid <- st_read(file.path(results_dir, glue("grid_results_{grid_label}.gpkg")), quiet = TRUE) |>
  st_make_valid() |>
  st_transform(ISO_METRIC_CRS)
grid$cell_area_m2 <- as.numeric(st_area(grid))

# Centroid of every grid cell
centroids <- grid |>
  select(cell_id) |>
  st_centroid()

# One row per cell x species, with the taxonomic group of the species
cell_species <- readRDS(file.path(results_dir, glue("gbif_cell_species_{grid_label}.rds"))) |>
  filter(!is.na(species)) |>
  mutate(
    taxon_group = case_when(
      class %in% ISO_PLANT_CLASSES ~ "plants",
      class == "Aves"              ~ "birds",
      class == "Mammalia"          ~ "mammals",
      TRUE                         ~ "other"
    )
  ) |>
  distinct(cell_id, species, taxon_group)

# Sampled cells: 1 when the cell has at least one species of the group. These
# are the sampling units of the Chao2 completeness estimate.
cell_sampling <- cell_species |>
  group_by(cell_id) |>
  summarise(
    sampled_species = 1L,
    sampled_plants  = as.integer(any(taxon_group == "plants")),
    sampled_birds   = as.integer(any(taxon_group == "birds")),
    sampled_mammals = as.integer(any(taxon_group == "mammals"))
  )

# One row per grid cell with the metrics that are summed or averaged
cells <- grid |>
  st_drop_geometry() |>
  transmute(
    cell_id               = cell_id,
    cell_area_m2          = cell_area_m2,
    n_records             = replace_na(as.numeric(n_records), 0),
    mean_ndvi             = as.numeric(mean_ndvi),
    gs_area_m2            = replace_na(as.numeric(gs_area_m2), 0),
    n_stops               = replace_na(as.numeric(n_stops), 0),
    nearest_stop_m        = as.numeric(nearest_stop_m),
    calenviro_ci_score    = as.numeric(calenviro_ci_score),
    calenviro_traffic_pct = as.numeric(calenviro_traffic_pct),
    sf_ej_score           = as.numeric(sf_ej_score)
  ) |>
  left_join(cell_sampling, by = "cell_id") |>
  mutate(
    sampled_species = replace_na(sampled_species, 0L),
    sampled_plants  = replace_na(sampled_plants, 0L),
    sampled_birds   = replace_na(sampled_birds, 0L),
    sampled_mammals = replace_na(sampled_mammals, 0L)
  )

# One row per cell x Muni route
route_cells <- readRDS(file.path(results_dir, glue("muni_route_cells_{grid_label}.rds"))) |>
  distinct(cell_id, route_id)

# =============================================================================
# 2. DuckDB session for the aggregations
# =============================================================================

con <- dbConnect(duckdb())
con |> dbExecute("SET memory_limit = '24GB';")
con |> dbExecute("SET temp_directory = '/tmp/duckdb_spill';")
con |> dbExecute("SET max_temp_directory_size = '100GB';")
con |> dbExecute("SET threads = 2;")

con |> duckdb_register("cells", cells)
con |> duckdb_register("cell_species", cell_species)
con |> duckdb_register("route_cells", route_cells)

# =============================================================================
# 3. One travel time at a time
# =============================================================================

travel_times <- sort(unique(isochrones$time_min))
raw_metrics <- list()

for (travel_time in travel_times) {
  tic(glue("{grid_label} {travel_mode} {travel_time} min"))

  isochrones_now <- isochrones |>
    filter(time_min == travel_time)

  # Support cells of every isochrone. st_within() returns, for each centroid,
  # the row numbers of the isochrones it falls inside; the two lines below
  # unroll that list into one row per (covered cell, isochrone origin) pair.
  isochrones_containing <- st_within(centroids, isochrones_now)
  pairs <- tibble(
    covered_cell_id = rep(centroids$cell_id, lengths(isochrones_containing)),
    origin_cell_id  = isochrones_now$cell_id[unlist(isochrones_containing)]
  )
  rm(isochrones_containing)
  message(glue("  {nrow(pairs)} cell-isochrone pairs"))

  con |> duckdb_register("pairs", pairs)

  # One row per isochrone: metrics summed or area-averaged over its support
  # cells, and the number of sampled cells of each taxonomic group. Each pair
  # matches exactly one row of `cells`, so this join does not multiply rows.
  # Averages skip cells without a value, as iso_weighted_mean() does.
  cell_metrics <- con |> dbGetQuery("
    SELECT
      pairs.origin_cell_id                    AS cell_id,
      count(*)                                AS n_cells_accessed,
      sum(cells.cell_area_m2)                 AS metric_support_area_m2,
      sum(cells.n_records)                    AS n_records_accessed,
      sum(cells.mean_ndvi * cells.cell_area_m2)
        / sum(cells.cell_area_m2) FILTER (WHERE cells.mean_ndvi IS NOT NULL)
                                              AS mean_ndvi,
      sum(cells.gs_area_m2)                   AS greenspace_area_m2,
      sum(cells.n_stops)                      AS n_stops_accessed,
      min(cells.nearest_stop_m)               AS nearest_stop_m,
      sum(cells.calenviro_ci_score * cells.cell_area_m2)
        / sum(cells.cell_area_m2) FILTER (WHERE cells.calenviro_ci_score IS NOT NULL)
                                              AS calenviro_ci_score,
      sum(cells.calenviro_traffic_pct * cells.cell_area_m2)
        / sum(cells.cell_area_m2) FILTER (WHERE cells.calenviro_traffic_pct IS NOT NULL)
                                              AS calenviro_traffic_pct,
      sum(cells.sf_ej_score * cells.cell_area_m2)
        / sum(cells.cell_area_m2) FILTER (WHERE cells.sf_ej_score IS NOT NULL)
                                              AS sf_ej_score,
      sum(cells.sampled_species)              AS n_sampled_cells_species,
      sum(cells.sampled_plants)               AS n_sampled_cells_plants,
      sum(cells.sampled_birds)                AS n_sampled_cells_birds,
      sum(cells.sampled_mammals)              AS n_sampled_cells_mammals
    FROM pairs
    JOIN cells
      ON cells.cell_id = pairs.covered_cell_id
    GROUP BY pairs.origin_cell_id
  ")

  # One row per isochrone: species richness of each taxonomic group, and the
  # counts Chao2 needs -- species detected in exactly one support cell
  # (uniques) and in exactly two (duplicates). The inner query has one row per
  # isochrone x species with the number of support cells the species was
  # detected in; it is the only step that multiplies rows (pairs x species per
  # cell) and it is reduced by its GROUP BY straight away.
  species_metrics <- con |> dbGetQuery("
    WITH origin_species AS (
      SELECT
        pairs.origin_cell_id,
        cell_species.species,
        cell_species.taxon_group,
        count(*) AS n_cells_detected
      FROM pairs
      JOIN cell_species
        ON cell_species.cell_id = pairs.covered_cell_id
      GROUP BY
        pairs.origin_cell_id,
        cell_species.species,
        cell_species.taxon_group
    )
    SELECT
      origin_cell_id                                                         AS cell_id,
      count(*)                                                               AS n_species_accessed,
      count(*) FILTER (WHERE taxon_group = 'plants')                         AS n_plants_accessed,
      count(*) FILTER (WHERE taxon_group = 'birds')                          AS n_birds_accessed,
      count(*) FILTER (WHERE taxon_group = 'mammals')                        AS n_mammals_accessed,
      count(*) FILTER (WHERE n_cells_detected = 1)                           AS n_uniques_species,
      count(*) FILTER (WHERE n_cells_detected = 2)                           AS n_duplicates_species,
      count(*) FILTER (WHERE n_cells_detected = 1 AND taxon_group = 'plants')  AS n_uniques_plants,
      count(*) FILTER (WHERE n_cells_detected = 2 AND taxon_group = 'plants')  AS n_duplicates_plants,
      count(*) FILTER (WHERE n_cells_detected = 1 AND taxon_group = 'birds')   AS n_uniques_birds,
      count(*) FILTER (WHERE n_cells_detected = 2 AND taxon_group = 'birds')   AS n_duplicates_birds,
      count(*) FILTER (WHERE n_cells_detected = 1 AND taxon_group = 'mammals') AS n_uniques_mammals,
      count(*) FILTER (WHERE n_cells_detected = 2 AND taxon_group = 'mammals') AS n_duplicates_mammals
    FROM origin_species
    GROUP BY origin_cell_id
  ")

  # One row per isochrone: number of different Muni routes crossing its
  # support cells
  route_metrics <- con |> dbGetQuery("
    SELECT
      pairs.origin_cell_id            AS cell_id,
      count(DISTINCT route_cells.route_id) AS unique_muni_routes
    FROM pairs
    JOIN route_cells
      ON route_cells.cell_id = pairs.covered_cell_id
    GROUP BY pairs.origin_cell_id
  ")

  con |> duckdb_unregister("pairs")
  rm(pairs)

  # Every origin keeps a row, including isochrones that contain no cell
  # centroid (n_cells_accessed = 0, metrics NA)
  raw_metrics[[as.character(travel_time)]] <- isochrones_now |>
    st_drop_geometry() |>
    select(cell_id) |>
    left_join(cell_metrics, by = "cell_id") |>
    left_join(species_metrics, by = "cell_id") |>
    left_join(route_metrics, by = "cell_id") |>
    mutate(
      mode     = travel_mode,
      time_min = travel_time
    )

  toc()
}

dbDisconnect(con, shutdown = TRUE)

# =============================================================================
# 4. Save
# =============================================================================

raw_metrics <- bind_rows(raw_metrics)

arrow::write_parquet(
  raw_metrics,
  file.path(out_dir, glue("raw_{grid_label}_{travel_mode}.parquet"))
)

# Rows and zero-support isochrones per travel time
raw_metrics |>
  group_by(mode, time_min) |>
  summarise(
    n_origins        = n(),
    n_zero_support   = sum(is.na(n_cells_accessed)),
    median_n_cells   = median(n_cells_accessed, na.rm = TRUE),
    median_n_species = median(n_species_accessed, na.rm = TRUE),
    .groups = "drop"
  ) |>
  print()
