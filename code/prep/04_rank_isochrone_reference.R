# =============================================================================
# Citywide reference scores for one grid: derived metrics and percentiles
# =============================================================================
# Stacks the raw rows of the three modes (03_compute_isochrone_reference.R),
# adds the derived metrics and the sample completeness, and ranks every metric
# within mode x travel time. Same conventions as
# 03_compute_isochrone_basi_AUDITED.R: percentile = dplyr::percent_rank() x 100
# rounded to 0.1, and metrics where lower is better are stored as 100 - that.
#
# Run from the repository root:
#   Rscript code/prep/04_rank_isochrone_reference.R 100m
#
# Reads   data/intermediate/isochrone_reference/raw_<grid>_<mode>.parquet
#         outputs/results/grid_results_<grid>.gpkg   (origin points for the .gpkg)
# Writes  outputs/results/isochrone_basi_<grid>.rds  read by the app
#         outputs/results/isochrone_basi_<grid>.gpkg same table as points
#
# The .rds stays .rds because the app reads it with readRDS().

library(sf)
library(dplyr)
library(tidyr)
library(glue)
library(arrow)

source("code/iso_metric_definitions.R")
# sample_completeness(), shared with the accumulation curves of the app
source("code/iso_accumulation_curves.R")

# Grid: "100m", "500m" or "1km"; set by hand when running interactively
grid_label <- commandArgs(trailingOnly = TRUE)[1]

raw_dir     <- "data/intermediate/isochrone_reference"
results_dir <- "outputs/results"
modes       <- c("walking", "cycling", "driving")

# =============================================================================
# 1. Stack the modes
# =============================================================================

reference <- file.path(raw_dir, glue("raw_{grid_label}_{modes}.parquet")) |>
  lapply(read_parquet) |>
  bind_rows()

# An isochrone with support cells but no species has no row in the species
# query: its counts are 0, not missing. Isochrones without any support cell
# keep NA everywhere.
has_support <- !is.na(reference$n_cells_accessed)
count_columns <- c(
  "n_species_accessed", "n_plants_accessed", "n_birds_accessed", "n_mammals_accessed",
  "n_uniques_species", "n_duplicates_species",
  "n_uniques_plants", "n_duplicates_plants",
  "n_uniques_birds", "n_duplicates_birds",
  "n_uniques_mammals", "n_duplicates_mammals",
  "unique_muni_routes"
)
for (count_column in count_columns) {
  no_rows <- has_support & is.na(reference[[count_column]])
  reference[[count_column]][no_rows] <- 0
}

# =============================================================================
# 2. Derived metrics and sample completeness
# =============================================================================

reference <- reference |>
  mutate(
    n_cells_accessed        = coalesce(as.integer(n_cells_accessed), 0L),
    metric_support_area_km2 = metric_support_area_m2 / 1e6,
    sampling_density_km2    = n_records_accessed / metric_support_area_km2,
    greenspace_pct          = pmin(100, 100 * greenspace_area_m2 / metric_support_area_m2),
    transit_access_score    = n_stops_accessed / metric_support_area_km2,
    completeness_species    = sample_completeness(
      n_species_accessed, n_uniques_species, n_duplicates_species, n_sampled_cells_species
    ),
    completeness_plants     = sample_completeness(
      n_plants_accessed, n_uniques_plants, n_duplicates_plants, n_sampled_cells_plants
    ),
    completeness_birds      = sample_completeness(
      n_birds_accessed, n_uniques_birds, n_duplicates_birds, n_sampled_cells_birds
    ),
    completeness_mammals    = sample_completeness(
      n_mammals_accessed, n_uniques_mammals, n_duplicates_mammals, n_sampled_cells_mammals
    ),
    reference_schema_version = ISO_METRIC_DEFINITION_VERSION
  )

# =============================================================================
# 3. Percentiles, strictly within mode x travel time
# =============================================================================

metric_names <- names(ISO_REFERENCE_METRICS)

reference <- reference |>
  group_by(mode, time_min) |>
  mutate(across(
    all_of(metric_names),
    \(metric) round(percent_rank(metric) * 100, 1),
    .names = "pctile_{.col}"
  )) |>
  ungroup()

# Metrics where a lower value is better: flip, so 100 is always the best
for (metric_name in metric_names) {
  if (ISO_REFERENCE_METRICS[[metric_name]]$direction == "lower") {
    percentile_column <- glue("pctile_{metric_name}")
    reference[[percentile_column]] <- 100 - reference[[percentile_column]]
  }
}

# Identity columns first
reference <- reference |>
  relocate(cell_id, mode, time_min) |>
  as_tibble()

# =============================================================================
# 4. Save
# =============================================================================

saveRDS(reference, file.path(results_dir, glue("isochrone_basi_{grid_label}.rds")))

# The same table as points at the centroid of each origin cell
origin_points <- st_read(file.path(results_dir, glue("grid_results_{grid_label}.gpkg")), quiet = TRUE) |>
  select(cell_id) |>
  st_transform(ISO_METRIC_CRS) |>
  st_centroid() |>
  st_transform(4326)

origin_points |>
  inner_join(reference, by = "cell_id") |>
  st_write(
    file.path(results_dir, glue("isochrone_basi_{grid_label}.gpkg")),
    layer = glue("isochrone_basi_{grid_label}"),
    delete_dsn = TRUE,
    quiet = TRUE
  )

# Per mode x travel time: origins, isochrones without support cells, and how
# many have a species richness and a completeness score
reference |>
  group_by(mode, time_min) |>
  summarise(
    n_origins              = n(),
    n_zero_support         = sum(n_cells_accessed == 0),
    median_n_cells         = median(n_cells_accessed),
    median_n_species       = median(n_species_accessed, na.rm = TRUE),
    n_with_completeness    = sum(!is.na(completeness_species)),
    median_completeness    = round(median(completeness_species, na.rm = TRUE), 2),
    .groups = "drop"
  ) |>
  print(width = Inf)
