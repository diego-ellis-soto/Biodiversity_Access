###############################################################################
# 03_compute_isochrone_basi.R — audited / harmonized version
#
# PURPOSE
#   For every precomputed isochrone (cell_id × mode × time_min), calculate one
#   independent raw metric row on the SAME 100 m grid support used by the Shiny
#   app, then calculate citywide percentile ranks strictly within mode × time.
#
# IMPORTANT
#   This script reuses the existing Mapbox isochrone polygons. It does NOT call
#   Mapbox and does NOT require rerunning precompute_isochrones_100m.R.
###############################################################################

library(sf)
library(tidyverse)
library(glue)
library(patchwork)
library(DBI)
library(duckdb)

source("code/iso_metric_definitions.R")
source("code/setup_unified.R")

# =============================================================================
# 0. CONFIGURATION
# =============================================================================
ISO_FILE     <- "outputs/isochrones/sf_isochrones_100m.gpkg"
GRID_FILE    <- "outputs/results/grid_results_100m.gpkg"
GBIF_PARQUET <- "data/cached/gbif_census_ndvi_anno.parquet"
OUT_DIR      <- "outputs/results"

SF_XLIM <- c(-122.535, -122.325)
SF_YLIM <- c(37.685, 37.840)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# 1. LOAD INPUTS
# =============================================================================
message("Loading precomputed isochrones...")
if (!file.exists(ISO_FILE)) stop(glue(
  "Isochrone file not found: {ISO_FILE}\n",
  "Run precompute_isochrones_100m.R first."
))
iso_all <- st_read(ISO_FILE, quiet = TRUE) |>
  st_make_valid()

message(glue(
  "  {nrow(iso_all)} rows | modes: {paste(unique(iso_all$mode), collapse='/')} | ",
  "times: {paste(sort(unique(iso_all$time_min)), collapse='/')} min"
))

message("Loading 100 m grid metrics...")
if (!file.exists(GRID_FILE)) stop(glue("Grid results not found: {GRID_FILE}"))
grid <- st_read(GRID_FILE, quiet = TRUE) |> st_make_valid()

required_grid_cols <- c(
  "cell_id", "n_records", "mean_ndvi", "gs_area_m2", "n_stops",
  "nearest_stop_m", "calenviro_ci_score", "calenviro_traffic_pct", "sf_ej_score"
)
missing_grid_cols <- setdiff(required_grid_cols, names(grid))
if (length(missing_grid_cols) > 0) {
  stop(
    "grid_results_100m.gpkg is missing required columns for the harmonized ",
    "isochrone definitions: ", paste(missing_grid_cols, collapse = ", ")
  )
}

# The single metric support definition used everywhere:
# include a 100 m grid cell iff its projected centroid falls inside the isochrone.
grid_proj <- st_transform(grid, ISO_METRIC_CRS)
grid_proj$cell_area_m2 <- as.numeric(st_area(grid_proj))
centroids_proj <- st_centroid(grid_proj) |> select(cell_id)

grid_attrs <- grid_proj |>
  st_drop_geometry() |>
  transmute(
    cell_id,
    cell_area_m2,
    n_records = replace_na(as.numeric(n_records), 0),
    mean_ndvi = as.numeric(mean_ndvi),
    gs_area_m2 = replace_na(as.numeric(gs_area_m2), 0),
    n_stops = replace_na(as.numeric(n_stops), 0),
    nearest_stop_m = as.numeric(nearest_stop_m),
    calenviro_ci_score = as.numeric(calenviro_ci_score),
    calenviro_traffic_pct = as.numeric(calenviro_traffic_pct),
    sf_ej_score = as.numeric(sf_ej_score)
  )

# =============================================================================
# 2. PREPARE CELL-LEVEL LOOKUPS USED BY BOTH STEP 5 AND SHINY
# =============================================================================
message("Preparing GBIF cell-to-species lookup...")
if (exists("gbif_grid") && inherits(gbif_grid, "sf") && nrow(gbif_grid) > 0) {
  gbif_cells <- gbif_grid |>
    st_drop_geometry() |>
    select(cell_id, species, class) |>
    filter(!is.na(cell_id), !is.na(species), species != "") |>
    distinct(cell_id, species, class)
} else {
  con <- dbConnect(duckdb::duckdb(), dbdir = ":memory:")
  on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
  
  gbif_bbox <- st_bbox(grid)
  gbif_cells <- tbl(con, glue("read_parquet('{GBIF_PARQUET}')")) |>
    filter(
      decimallongitude >= !!gbif_bbox[["xmin"]],
      decimallongitude <= !!gbif_bbox[["xmax"]],
      decimallatitude  >= !!gbif_bbox[["ymin"]],
      decimallatitude  <= !!gbif_bbox[["ymax"]]
    ) |>
    select(species, class, decimallongitude, decimallatitude) |>
    collect() |>
    rename(decimalLongitude = decimallongitude, decimalLatitude = decimallatitude) |>
    filter(!is.na(species), species != "") |>
    st_as_sf(coords = c("decimalLongitude", "decimalLatitude"), crs = 4326, remove = FALSE) |>
    st_join(grid["cell_id"], join = st_within, left = FALSE) |>
    st_drop_geometry() |>
    filter(!is.na(cell_id)) |>
    select(cell_id, species, class) |>
    distinct(cell_id, species, class)
  
  dbDisconnect(con, shutdown = TRUE)
}

attr(gbif_cells, "iso_metric_definition_version") <- ISO_METRIC_DEFINITION_VERSION
saveRDS(gbif_cells, file.path(OUT_DIR, "gbif_cell_species_100m.rds"))
message(glue(
  "  {n_distinct(gbif_cells$species)} identified species across ",
  "{n_distinct(gbif_cells$cell_id)} cells"
))

gbif_birds <- gbif_cells |> filter(class == "Aves")
gbif_mammals <- gbif_cells |> filter(class == "Mammalia")
gbif_plants <- gbif_cells |> filter(class %in% ISO_PLANT_CLASSES)

message("Preparing 100 m cell-to-Muni-route lookup...")
if (is.null(gtfs_routes_sf) || !inherits(gtfs_routes_sf, "sf") ||
    !("route_id" %in% names(gtfs_routes_sf))) {
  stop(
    "gtfs_routes_sf with a route_id column is required to compute the ",
    "Route Access axis. setup_unified.R did not provide it."
  )
}

routes_proj <- gtfs_routes_sf |>
  select(route_id) |>
  filter(!is.na(route_id)) |>
  st_make_valid() |>
  st_transform(st_crs(grid_proj))

route_cells <- st_join(
  grid_proj["cell_id"],
  routes_proj["route_id"],
  join = st_intersects,
  left = FALSE
) |>
  st_drop_geometry() |>
  distinct(cell_id, route_id)

attr(route_cells, "iso_metric_definition_version") <- ISO_METRIC_DEFINITION_VERSION
saveRDS(route_cells, file.path(OUT_DIR, "muni_route_cells_100m.rds"))
message(glue(
  "  {n_distinct(route_cells$route_id)} route IDs intersect ",
  "{n_distinct(route_cells$cell_id)} grid cells"
))

# =============================================================================
# 3. MAIN LOOP — ONE RAW ROW PER ISOCHRONE
# =============================================================================
message("\n=== Main aggregation loop ===")
groups <- iso_all |>
  st_drop_geometry() |>
  distinct(mode, time_min) |>
  arrange(mode, time_min)
all_chunks <- vector("list", nrow(groups))
grand_start <- proc.time()[["elapsed"]]

for (g in seq_len(nrow(groups))) {
  MODE <- as.character(groups$mode[g])
  TIME_MIN <- as.numeric(groups$time_min[g])
  group_start <- proc.time()[["elapsed"]]
  message(glue("\n[{g}/{nrow(groups)}] mode={MODE} time={TIME_MIN} min"))
  
  # Give the two cell IDs distinct names BEFORE st_join(). Different sf/dplyr
  # versions suffix duplicate column names differently (e.g. .x/.y vs .1), so
  # relying on post-join names such as `cell_id.1` is brittle.
  iso_group <- iso_all |>
    filter(mode == MODE, time_min == TIME_MIN) |>
    select(cell_id, mode, time_min) |>
    rename(origin_cell_id = cell_id) |>
    st_transform(st_crs(centroids_proj))
  
  covered_centroids <- centroids_proj |>
    rename(covered_cell_id = cell_id)
  
  # EXACT shared support rule: 100 m cell centroid within this one isochrone.
  covered <- st_join(
    covered_centroids,
    iso_group,
    join = st_within,
    left = FALSE
  ) |>
    st_drop_geometry() |>
    select(covered_cell_id, origin_cell_id) |>
    distinct(covered_cell_id, origin_cell_id)
  
  message(glue(
    "  {nrow(covered)} cell-isochrone pairs | mean cells/isochrone: ",
    "{round(nrow(covered) / nrow(iso_group), 1)}"
  ))
  
  metrics_agg <- covered |>
    left_join(grid_attrs, by = c("covered_cell_id" = "cell_id"))
  
  non_species <- metrics_agg |>
    group_by(origin_cell_id) |>
    summarise(
      n_cells_accessed = n_distinct(covered_cell_id),
      metric_support_area_m2 = sum(cell_area_m2[is.finite(cell_area_m2)], na.rm = TRUE),
      n_records_accessed = sum(replace_na(n_records, 0), na.rm = TRUE),
      mean_ndvi = iso_weighted_mean(mean_ndvi, cell_area_m2),
      greenspace_area_m2 = sum(replace_na(gs_area_m2, 0), na.rm = TRUE),
      n_stops_accessed = sum(replace_na(n_stops, 0), na.rm = TRUE),
      nearest_stop_m = iso_safe_min(nearest_stop_m),
      calenviro_ci_score = iso_weighted_mean(calenviro_ci_score, cell_area_m2),
      calenviro_traffic_pct = iso_weighted_mean(calenviro_traffic_pct, cell_area_m2),
      sf_ej_score = iso_weighted_mean(sf_ej_score, cell_area_m2),
      .groups = "drop"
    ) |>
    mutate(
      metric_support_area_km2 = metric_support_area_m2 / 1e6,
      sampling_density_km2 = if_else(
        metric_support_area_km2 > 0,
        n_records_accessed / metric_support_area_km2,
        NA_real_
      ),
      greenspace_pct = if_else(
        metric_support_area_m2 > 0,
        pmin(100, 100 * greenspace_area_m2 / metric_support_area_m2),
        NA_real_
      ),
      transit_access_score = if_else(
        metric_support_area_km2 > 0,
        n_stops_accessed / metric_support_area_km2,
        NA_real_
      )
    )
  
  covered_slim <- covered |> select(covered_cell_id, origin_cell_id)
  
  species_agg <- covered_slim |>
    left_join(gbif_cells, by = c("covered_cell_id" = "cell_id"), relationship = "many-to-many") |>
    group_by(origin_cell_id) |>
    summarise(n_species_accessed = n_distinct(species, na.rm = TRUE), .groups = "drop")
  
  birds_agg <- covered_slim |>
    left_join(gbif_birds, by = c("covered_cell_id" = "cell_id"), relationship = "many-to-many") |>
    group_by(origin_cell_id) |>
    summarise(n_birds_accessed = n_distinct(species, na.rm = TRUE), .groups = "drop")
  
  mammals_agg <- covered_slim |>
    left_join(gbif_mammals, by = c("covered_cell_id" = "cell_id"), relationship = "many-to-many") |>
    group_by(origin_cell_id) |>
    summarise(n_mammals_accessed = n_distinct(species, na.rm = TRUE), .groups = "drop")
  
  plants_agg <- covered_slim |>
    left_join(gbif_plants, by = c("covered_cell_id" = "cell_id"), relationship = "many-to-many") |>
    group_by(origin_cell_id) |>
    summarise(n_plants_accessed = n_distinct(species, na.rm = TRUE), .groups = "drop")
  
  route_agg <- covered_slim |>
    left_join(route_cells, by = c("covered_cell_id" = "cell_id"), relationship = "many-to-many") |>
    group_by(origin_cell_id) |>
    summarise(unique_muni_routes = n_distinct(route_id, na.rm = TRUE), .groups = "drop")
  
  # Preserve EVERY precomputed origin in the reference population, even when an
  # isochrone contains zero 100 m grid centroids under the shared support rule.
  # Those zero-support origins remain as rows with n_cells_accessed = 0 and NA
  # scored metrics; percentile functions later use only finite metric values.
  origin_keys <- iso_group |>
    st_drop_geometry() |>
    distinct(origin_cell_id)
  
  if (nrow(origin_keys) != nrow(iso_group)) {
    stop(
      "Duplicate origin_cell_id values detected for ", MODE, " ", TIME_MIN,
      " min: ", nrow(iso_group), " isochrone rows but ", nrow(origin_keys),
      " unique origins."
    )
  }
  
  summary_group <- origin_keys |>
    left_join(non_species, by = "origin_cell_id") |>
    left_join(species_agg, by = "origin_cell_id") |>
    left_join(birds_agg, by = "origin_cell_id") |>
    left_join(mammals_agg, by = "origin_cell_id") |>
    left_join(plants_agg, by = "origin_cell_id") |>
    left_join(route_agg, by = "origin_cell_id") |>
    mutate(
      n_cells_accessed = dplyr::coalesce(as.integer(n_cells_accessed), 0L),
      mode = MODE,
      time_min = TIME_MIN,
      reference_schema_version = ISO_METRIC_DEFINITION_VERSION
    ) |>
    rename(cell_id = origin_cell_id)
  
  stopifnot(nrow(summary_group) == nrow(iso_group))
  n_zero_support <- sum(summary_group$n_cells_accessed == 0L, na.rm = TRUE)
  
  elapsed <- round(proc.time()[["elapsed"]] - group_start, 1)
  message(glue(
    "  Done in {elapsed} s | {nrow(summary_group)} origin rows | ",
    "{n_zero_support} zero-support origins retained with NA metrics"
  ))
  all_chunks[[g]] <- summary_group
}

message(glue(
  "\nAll groups done in {round((proc.time()[['elapsed']] - grand_start) / 60, 1)} min"
))

# =============================================================================
# 4. PERCENTILES — STRICTLY WITHIN MODE × TIME
# =============================================================================
message("Computing within-mode × within-time percentile ranks...")
basi_long <- bind_rows(all_chunks)

raw_metric_cols <- names(ISO_REFERENCE_METRICS)
missing_raw <- setdiff(raw_metric_cols, names(basi_long))
if (length(missing_raw) > 0) {
  stop("Corrected Step-5 output is missing raw metrics: ", paste(missing_raw, collapse = ", "))
}

basi_pctile <- basi_long |>
  group_by(mode, time_min) |>
  mutate(across(
    .cols = all_of(raw_metric_cols),
    .fns = list(pctile = ~ round(dplyr::percent_rank(.x) * 100, 1)),
    .names = "pctile_{.col}"
  )) |>
  ungroup()

# Step-5 stored reference percentiles retain dplyr::percent_rank() semantics.
# Lower-better burden/distance metrics are inverted once here.
for (nm in raw_metric_cols) {
  if (identical(ISO_REFERENCE_METRICS[[nm]]$direction, "lower")) {
    pcol <- paste0("pctile_", nm)
    basi_pctile[[pcol]] <- 100 - basi_pctile[[pcol]]
  }
}

# Hard QA: each reference group contains one mode and one time only.
qa_groups <- basi_pctile |>
  group_by(mode, time_min) |>
  summarise(
    n_rows = n(),
    n_modes = n_distinct(mode),
    n_times = n_distinct(time_min),
    .groups = "drop"
  )
stopifnot(all(qa_groups$n_modes == 1L), all(qa_groups$n_times == 1L))

message(glue("  {nrow(basi_pctile)} rows | {ncol(basi_pctile)} columns"))

# =============================================================================
# 5. ATTACH ORIGIN CENTROID GEOMETRY
# =============================================================================
centroids_wgs84 <- st_transform(centroids_proj, 4326)
# Do not assume the sf geometry column is literally named `geometry`; GPKG
# inputs often preserve names such as `geom`. Build an explicit sfc lookup.
centroid_lookup <- tibble::tibble(cell_id = centroids_wgs84$cell_id)
centroid_lookup$centroid_geom <- sf::st_geometry(centroids_wgs84)

basi_sf <- basi_pctile |>
  left_join(centroid_lookup, by = "cell_id") |>
  st_as_sf(sf_column_name = "centroid_geom")

# =============================================================================
# 6. SAVE OUTPUTS
# =============================================================================
message("Saving corrected Step-5 outputs...")
saveRDS(basi_pctile, file.path(OUT_DIR, "isochrone_basi_100m.rds"))
write_csv(basi_pctile, file.path(OUT_DIR, "isochrone_basi_100m.csv"))
st_write(
  basi_sf,
  file.path(OUT_DIR, "isochrone_basi_100m.gpkg"),
  delete_dsn = TRUE,
  quiet = TRUE
)
message(glue("  Saved corrected reference outputs to {OUT_DIR}/"))
message("  Saved Shiny support lookup: gbif_cell_species_100m.rds")
message("  Saved Shiny support lookup: muni_route_cells_100m.rds")

# =============================================================================
# 7. SANITY-CHECK MAP
# =============================================================================
message("Generating sanity-check maps...")
map_theme <- theme_minimal(base_size = 8) +
  theme(
    axis.text = element_blank(), axis.ticks = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold", size = 8),
    plot.subtitle = element_text(size = 6, color = "grey40"),
    legend.key.width = unit(0.3, "cm"),
    legend.title = element_text(size = 6),
    legend.text = element_text(size = 5),
    plot.margin = margin(3, 3, 3, 3)
  )

make_sanity_map <- function(mode_val, time_val) {
  dat <- basi_sf |> filter(mode == mode_val, time_min == time_val)
  ggplot(dat) +
    geom_sf(aes(color = pctile_n_species_accessed), size = 0.15, shape = 15) +
    scale_color_distiller(
      palette = "RdYlGn", direction = 1, name = "Pctile",
      limits = c(0, 100), na.value = "grey85"
    ) +
    coord_sf(xlim = SF_XLIM, ylim = SF_YLIM, expand = FALSE) +
    labs(
      title = glue("{mode_val} | {time_val} min"),
      subtitle = "Species-access percentile"
    ) +
    map_theme
}

panels <- map2(
  rep(c("walking", "cycling", "driving"), each = 3),
  rep(c(5, 10, 15), times = 3),
  make_sanity_map
)

sanity_panel <- wrap_plots(panels, ncol = 3) +
  plot_annotation(
    title = "Isochrone-level species access — same-mode × same-time percentiles",
    subtitle = "All raw metrics use the shared 100 m centroid-support definition",
    caption = glue("Definition version: {ISO_METRIC_DEFINITION_VERSION} | {Sys.Date()}")
  )

ggsave(
  file.path(OUT_DIR, "isochrone_pctile_maps_100m.png"),
  sanity_panel, width = 12, height = 12, dpi = 160, units = "in"
)

# =============================================================================
# 8. CONSOLE QA SUMMARY
# =============================================================================
message("\n=== Corrected isochrone reference QA ===")
finite_summary <- basi_pctile |>
  group_by(mode, time_min) |>
  summarise(
    n_origins = n(),
    across(all_of(raw_metric_cols), ~ sum(is.finite(.x)), .names = "finite_{.col}"),
    .groups = "drop"
  ) |>
  arrange(mode, time_min)
print(finite_summary, n = Inf, width = Inf)

message("\nReference schema version: ", ISO_METRIC_DEFINITION_VERSION)
message("Step 5 complete. Do NOT rerun Mapbox precomputation.")
