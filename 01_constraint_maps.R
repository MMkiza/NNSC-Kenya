# ==============================================================================
# 01_constraint_maps.R
# Kenya evidence synthesis on non-nutrient soil constraints — Objective 1
# Spatial context of the constraints: cropland, indicator maps, the share of
# cropland where each constraint is severe, and co-occurring constraints.
#
# Author : Mordecai Mkiza (ABC); methodological review with Claude.AI
#
# Role in the workflow
#   01_constraint_maps.R    -> maps, cropland shares, and the indicator rasters
#   02_prepare_evidence.R   -> reads the rasters to classify study sites (tier 2)
#   03_synthesis.R          -> effect sizes and models
#
# This script describes WHERE constraints are likely on cropland. It does not
# produce new soil maps: it uses published global layers (SoilGrids 2.0, SRTM,
# WorldClim, GLAD cropland). A detailed national mapping exercise is being done
# by another team; this script only provides the context needed for the
# synthesis and must not be presented as a substitute for that work.
#
# Changes from the earlier version (from the internal review)
#   - Each indicator is documented with its source, resolution and limitations
#     (indicator_sources.csv), and the maps say "risk" or "indicator", not
#     "constraint present": modelled layers do not prove a constraint at a site.
#   - Terminology: "drought-proneness" is replaced by two separate indicators:
#       low water-holding capacity (sand, a SOIL property) and
#       moisture-limited climate (annual rainfall, a CLIMATE property).
#   - Compaction from bulk density and erosion from 1 km slope are flagged as
#     weak proxies.
#   - New: share of cropland where each constraint is severe (national and by
#     county), which the Results need to say how extensive each constraint is.
#   - New: number of co-occurring severe constraints per cell.
#   - Thresholds are identical to 02_prepare_evidence.R (keep them in sync).
#   - CEC is no longer mapped by default: because no practice in the evidence base is
#     linked to it.
#
# OUTPUTS
#   outputs/maps/                Fig 1 cropland, Fig 2 indicators, co-occurrence map
#   outputs/maps/*.csv           indicator_sources, cropland shares, county table
#   outputs/constraint_layers/   ph, som, bd, sand, slope, rain (.tif) for 02_prepare_evidence.R
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================
required_packages <- c("geodata", "terra", "sf", "ggplot2", "patchwork", "dplyr", "tidyr", "scales")
new_packages <- setdiff(required_packages, rownames(installed.packages()))
if (length(new_packages)) install.packages(new_packages)
suppressPackageStartupMessages({
  library(geodata); library(terra); library(sf); library(ggplot2); library(patchwork)
  library(dplyr); library(tidyr); library(scales)
})
sf_use_s2(FALSE)

# ---- Settings (edit) ---------------------------------------------------------
PROJECT_DIR <- "."
OUT_DIR     <- file.path(PROJECT_DIR, "outputs")
MAPS_DIR    <- file.path(OUT_DIR, "maps")
RASTER_DIR  <- file.path(OUT_DIR, "constraint_layers")   # read by 02_prepare_evidence.R
CACHE_DIR   <- file.path(PROJECT_DIR, "geodata_cache")    # downloads are kept here
for (d in c(MAPS_DIR, RASTER_DIR, CACHE_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

ISO3          <- "KEN"
CROPLAND_YEAR <- 2019
SOM_FACTOR    <- 1.724            # van Bemmelen factor, SOC -> SOM
MIN_CROPLAND  <- 0.05             # cells with < 5% cropland are ignored in cropland shares

# DECISION: "severe" thresholds — identical to THR in 02_prepare_evidence.R
THR <- list(ph = 5.5, som = 2, bd = 1.45, sand = 50, slope = 5, rain = 800)

out <- function(f) file.path(MAPS_DIR, f)
save_csv <- function(x, f) write.csv(x, out(f), row.names = FALSE, fileEncoding = "UTF-8")
dash <- "–"
class_def <- function(cuts) list(breaks = c(-Inf, as.numeric(cuts), Inf),
  labels = c(paste0("<", cuts[1]), paste0(head(cuts, -1), dash, cuts[-1]), paste0(">", tail(cuts, 1))))


# ==============================================================================
# 1. BOUNDARIES
# ==============================================================================
kenya       <- gadm(country = ISO3, level = 0, path = CACHE_DIR)
counties    <- gadm(country = ISO3, level = 1, path = CACHE_DIR)
kenya_sf    <- st_as_sf(kenya)
counties_sf <- st_as_sf(counties)


# ==============================================================================
# 2. CROPLAND (Fig 1)
# ==============================================================================
# Potapov et al. (2022) Nature Food 3:19-28; GLAD 3 km layer (% cropland per cell).
options(timeout = max(3600, getOption("timeout")))
crop_file <- file.path(CACHE_DIR, sprintf("Global_cropland_3km_%d.tif", CROPLAND_YEAR))
if (!file.exists(crop_file))
  download.file(sprintf("https://glad.geog.umd.edu/Potapov/Global_Crop/Data/Global_cropland_3km_%d.tif",
                        CROPLAND_YEAR), crop_file, mode = "wb")
crop_frac <- mask(crop(rast(crop_file), ext(kenya) + 0.1), kenya) / 100

cell_km2 <- cellSize(crop_frac, unit = "km")
crop_km2 <- global(crop_frac * cell_km2, "sum", na.rm = TRUE)[[1]]
land_km2 <- global(mask(cell_km2, crop_frac), "sum", na.rm = TRUE)[[1]]

df_crop <- as.data.frame(crop_frac * 100, xy = TRUE, na.rm = TRUE); names(df_crop)[3] <- "pct"
df_crop$class <- cut(df_crop$pct, c(-Inf, 1, 5, 10, 25, 50, 75, Inf),
                     c("< 1%", "1-5%", "5-10%", "10-25%", "25-50%", "50-75%", "> 75%"), include.lowest = TRUE)
fig1 <- ggplot() +
  geom_raster(data = df_crop, aes(x, y, fill = class)) +
  geom_sf(data = counties_sf, fill = NA, colour = "grey35", linewidth = 0.1) +
  geom_sf(data = kenya_sf, fill = NA, colour = "black", linewidth = 0.4) +
  scale_fill_manual(values = c("#f1eee2", "#d9efb5", "#a8d981", "#6bbf59", "#2f9e44", "#1b6e2f", "#0a4220"),
                    name = "Cropland cover\nper ~3 km cell", drop = FALSE) +
  coord_sf(expand = FALSE) +
  labs(x = NULL, y = NULL,
       caption = sprintf("Cropland %d: ~%s km² (%.1f%% of Kenya). Data: Potapov et al. (2022); boundaries: GADM.",
                         CROPLAND_YEAR, format(round(crop_km2), big.mark = ","), 100 * crop_km2 / land_km2)) +
  theme_minimal(base_size = 11) + theme(plot.caption = element_text(size = 8, colour = "grey30"))
ggsave(out("Fig1_cropland.png"), fig1, width = 8, height = 9, dpi = 300, bg = "white")


# ==============================================================================
# 3. INDICATOR LAYERS
# ==============================================================================
load_soil <- function(var) crop(soil_world(var = var, depth = 5, stat = "mean", path = CACHE_DIR), kenya, mask = TRUE)

ph  <- load_soil("phh2o")                         # pH in water
som <- load_soil("soc") / 10 * SOM_FACTOR          # SOC g/kg -> SOM %
bd  <- load_soil("bdod")                           # bulk density, g cm-3 (kg/dm3)
snd <- load_soil("sand")                           # sand, %
elev  <- crop(elevation_30s(country = ISO3, path = CACHE_DIR), kenya, mask = TRUE)
slope <- terrain(elev, v = "slope", unit = "degrees")
# Annual rainfall: WorldClim 2.1 monthly precipitation (1970-2000 normals), summed
prec <- worldclim_country(country = ISO3, var = "prec", res = 0.5, path = CACHE_DIR)
rain <- crop(sum(prec), kenya, mask = TRUE)

# Put every layer on the soil grid so cells line up for co-occurrence
grid <- ph
layers <- list(ph = ph, som = som, bd = bd, sand = snd,
               slope = resample(slope, grid, method = "bilinear"),
               rain  = resample(rain,  grid, method = "bilinear"))
for (k in names(layers)) names(layers[[k]]) <- k

# Unit sanity checks (stop early if a download returned unexpected units)
rng <- sapply(layers, function(r) as.numeric(global(r, range, na.rm = TRUE)))
print(round(rng, 2))
stopifnot(rng[2, "ph"] < 11, rng[2, "bd"] < 2.5, rng[2, "sand"] <= 100, rng[2, "rain"] > 100)

for (k in names(layers)) writeRaster(layers[[k]], file.path(RASTER_DIR, paste0(k, ".tif")), overwrite = TRUE)

# Indicator documentation (answers the review comment on sources)
indicator_sources <- tibble::tribble(
  ~constraint,                   ~indicator,                       ~severe_if,          ~source,                                     ~resolution,             ~type,                 ~limitations,
  "Soil acidity",                "pH (H2O), 0-5 cm",               "pH < 5.5",          "SoilGrids 2.0 (Poggio et al., 2021)",       "250 m, aggregated ~1 km", "Modelled",           "Topsoil only; does not give exchangeable Al or acidity saturation",
  "SOM depletion",               "SOM (%), 0-5 cm (SOC x 1.724)",  "SOM < 2%",          "SoilGrids 2.0",                             "250 m, aggregated ~1 km", "Modelled",           "Shows SOM level, not its decline over time",
  "Soil compaction and structure","Bulk density (g cm-3), 0-5 cm", "BD > 1.45",         "SoilGrids 2.0",                             "250 m, aggregated ~1 km", "Modelled (weak proxy)","Compaction is management-driven and below the topsoil; BD maps capture little of it",
  "Low water-holding capacity",  "Sand (%), 0-5 cm",               "Sand > 50%",        "SoilGrids 2.0",                             "250 m, aggregated ~1 km", "Modelled",           "Texture only; no direct water-holding or soil moisture",
  "Moisture-limited climate",    "Annual rainfall (mm)",           "Rainfall < 800 mm", "WorldClim 2.1 (Fick & Hijmans, 2017)",      "30 arc-sec (~1 km)",      "Interpolated climate","Long-term mean; no seasonality or soil moisture; an aridity index would be better",
  "Erosion risk",                "Slope (degrees)",                "Slope > 5",         "SRTM via geodata (Farr et al., 2007)",      "30 arc-sec (~1 km)",      "Derived (weak proxy)","1 km slope understates steep land; ignores rainfall erosivity, cover and soil erodibility",
  "Soil-borne pests, salinity, waterlogging", "None mapped",       "-",                 "-",                                         "-",                       "-",                  "No suitable national layer used here; rely on national assessments"
)
save_csv(indicator_sources, "indicator_sources.csv")


# ==============================================================================
# 4. HOW EXTENSIVE IS EACH CONSTRAINT ON CROPLAND?
# ==============================================================================
severe_fun <- list(ph = function(x) x < THR$ph, som = function(x) x < THR$som, bd = function(x) x > THR$bd,
                   sand = function(x) x > THR$sand, slope = function(x) x > THR$slope, rain = function(x) x < THR$rain)
labels_k <- c(ph = "Soil acidity (pH < 5.5)", som = "Low SOM (< 2%)", bd = "Compaction risk (BD > 1.45)",
              sand = "Low water-holding capacity (sand > 50%)", slope = "Erosion risk (slope > 5 degrees)",
              rain = "Moisture-limited climate (< 800 mm)")

# Cropland area (km2) per cell on the indicator grid; cells with < MIN_CROPLAND ignored
w <- resample(crop_frac, grid, method = "bilinear")
w <- ifel(w < MIN_CROPLAND, NA, w) * cellSize(grid, unit = "km")
severe_stack <- rast(lapply(names(layers), function(k) severe_fun[[k]](layers[[k]])))
names(severe_stack) <- names(layers)

national <- dplyr::bind_rows(lapply(names(layers), function(k) {
  v <- values(c(severe_stack[[k]], w), mat = TRUE); v <- v[complete.cases(v), , drop = FALSE]
  tibble::tibble(key = k, indicator = labels_k[[k]],
                 cropland_km2_assessed = sum(v[, 2]),
                 cropland_km2_severe = sum(v[, 2] * v[, 1]),
                 pct_cropland_severe = 100 * sum(v[, 2] * v[, 1]) / sum(v[, 2]))
}))
print(national); save_csv(national, "cropland_share_severe_national.csv")

# By county: share of each county's cropland where each constraint is severe
county_crop_km2 <- terra::extract(w, counties, fun = "sum", na.rm = TRUE)[[2]]
county_tab <- dplyr::bind_rows(lapply(names(layers), function(k) {
  sev <- terra::extract(severe_stack[[k]] * w, counties, fun = "sum", na.rm = TRUE)[[2]]
  tibble::tibble(county = counties$NAME_1, key = paste0("pct_severe_", k),
                 value = 100 * sev / county_crop_km2)
})) %>%
  pivot_wider(names_from = key, values_from = value) %>%
  mutate(cropland_km2 = county_crop_km2, .after = county) %>%
  arrange(desc(cropland_km2))
save_csv(county_tab, "cropland_severe_by_county.csv")

# Co-occurrence: how many soil constraints are severe in the same cell?
# DECISION: rainfall is excluded from the count (climate, not soil); compaction is
# included but its weak proxy status must be stated.
soil_keys <- c("ph", "som", "bd", "sand", "slope")
n_severe  <- sum(severe_stack[[soil_keys]], na.rm = TRUE)
n_severe  <- mask(n_severe, grid)
v <- values(c(n_severe, w), mat = TRUE); v <- v[complete.cases(v), , drop = FALSE]
cooccur <- tibble::tibble(n_constraints = pmin(v[, 1], 3), km2 = v[, 2]) %>%
  mutate(n_constraints = if_else(n_constraints == 3, "3 or more", as.character(n_constraints))) %>%
  group_by(n_constraints) %>% summarise(cropland_km2 = sum(km2), .groups = "drop") %>%
  mutate(pct_cropland = 100 * cropland_km2 / sum(cropland_km2))
print(cooccur); save_csv(cooccur, "cropland_cooccurring_constraints.csv")


# ==============================================================================
# 5. MAPS (Fig 2 and co-occurrence)
# ==============================================================================
specs <- list(
  ph    = c(class_def(c("5.0", "5.5", "6.0", "6.5", "7.3", "8.0")), list(title = "a. Soil acidity",
            legend = "pH (H₂O)", colours = c("#b2182b", "#ef6548", "#fdae61", "#fee08b", "#d9ef8b", "#91bfdb", "#4575b4"))),
  slope = c(class_def(c("1", "2", "3", "5", "8")), list(title = "b. Erosion risk (slope)",
            legend = "Slope (degrees)", colours = c("#ffffcc", "#fed976", "#fd8d3c", "#e31a1c", "#b10026", "#67001f"))),
  som   = c(class_def(c("2", "3", "4", "6", "8")), list(title = "c. Soil organic matter",
            legend = "SOM (%)", colours = c("#ffffe5", "#d9f0a3", "#addd8e", "#78c679", "#238443", "#004529"))),
  bd    = c(class_def(c("1.0", "1.2", "1.35", "1.45", "1.55")), list(title = "d. Compaction risk (bulk density)",
            legend = "Bulk density (g cm⁻³)", colours = c("#fff5f0", "#fcbba1", "#fb6a4a", "#cb181d", "#8c0f14", "#4d0a0d"))),
  sand  = c(class_def(c("20", "30", "40", "50", "60")), list(title = "e. Low water-holding capacity",
            legend = "Sand (%)", colours = c("#fff7bc", "#fee391", "#fec44f", "#ec9a29", "#c2641a", "#7f3b08"))),
  rain  = c(class_def(c("400", "600", "800", "1000", "1400")), list(title = "f. Moisture-limited climate",
            legend = "Annual rainfall (mm)", colours = c("#8c510a", "#d8b365", "#f6e8c3", "#c7eae5", "#5ab4ac", "#01665e")))
)
bb <- as.vector(ext(kenya)); ylim <- c(bb[["ymin"]], bb[["ymax"]])
xlim <- mean(c(bb[["xmin"]], bb[["xmax"]])) + c(-1, 1) * diff(ylim) * 1.2 / 2

panel <- function(k) {
  s <- specs[[k]]
  df <- as.data.frame(layers[[k]], xy = TRUE, na.rm = TRUE); names(df)[3] <- "value"
  df$class <- cut(df$value, s$breaks, s$labels, right = FALSE)
  pct <- round(national$pct_cropland_severe[national$key == k])
  ggplot() +
    geom_sf(data = kenya_sf, fill = "#cfe3f1", colour = NA) +
    geom_raster(data = df, aes(x, y, fill = class)) +
    geom_sf(data = kenya_sf, fill = NA, colour = "grey15", linewidth = 0.35) +
    scale_fill_manual(values = setNames(s$colours, s$labels), name = s$legend, drop = FALSE) +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
    guides(fill = guide_legend(nrow = 1, title.position = "top", title.hjust = 0.5, label.position = "bottom",
                               keywidth = unit(1.6, "cm"), keyheight = unit(0.4, "cm"))) +
    labs(title = s$title, subtitle = sprintf("Severe on %d%% of cropland", pct)) +
    theme_void(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 15, hjust = 0.5),
          plot.subtitle = element_text(size = 12, hjust = 0.5, colour = "grey25"),
          legend.position = "bottom", legend.title = element_text(size = 11, face = "bold"),
          legend.text = element_text(size = 10), plot.margin = margin(6, 6, 6, 6))
}
fig2 <- (panel("ph") | panel("slope") | panel("som")) / (panel("bd") | panel("sand") | panel("rain")) +
  plot_annotation(caption = paste0("Soil: SoilGrids 2.0 (0–5 cm). Slope: SRTM. Rainfall: WorldClim 2.1. ",
                                   "Modelled indicators of constraint risk, not site observations. ",
                                   "Light blue = water or no data."),
                  theme = theme(plot.caption = element_text(size = 10, hjust = 0.5)))
ggsave(out("Fig2_constraint_indicators.png"), fig2, width = 17, height = 12.5, dpi = 300, bg = "white")

# Co-occurrence map (cropland cells only)
df_n <- as.data.frame(c(n_severe, w), xy = TRUE, na.rm = TRUE); names(df_n)[3:4] <- c("n", "w")
df_n$n <- factor(pmin(df_n$n, 3), levels = 0:3, labels = c("0", "1", "2", "3 or more"))
figS <- ggplot() +
  geom_sf(data = kenya_sf, fill = "grey92", colour = NA) +
  geom_raster(data = df_n, aes(x, y, fill = n)) +
  geom_sf(data = counties_sf, fill = NA, colour = "grey40", linewidth = 0.1) +
  geom_sf(data = kenya_sf, fill = NA, colour = "black", linewidth = 0.35) +
  scale_fill_manual(values = c("#f7f7f7", "#fdbe85", "#e6550d", "#a63603"), name = "Severe soil constraints\n(cropland cells)") +
  coord_sf(expand = FALSE) + labs(x = NULL, y = NULL,
    caption = "Counts acidity, low SOM, compaction risk, low water-holding capacity and erosion risk. Grey = < 5% cropland.") +
  theme_minimal(base_size = 11)
ggsave(out("FigS_cooccurring_constraints.png"), figS, width = 8, height = 9, dpi = 300, bg = "white")

writeLines(capture.output(sessionInfo()), out("sessionInfo_maps.txt"))
message("Done. Rasters for 02_prepare_evidence.R: ", normalizePath(RASTER_DIR))
