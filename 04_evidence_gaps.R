# ==============================================================================
# 04_evidence_gaps.R  —  Module 7: constraint evidence profile and evidence gaps
# Kenya evidence synthesis on non-nutrient soil constraints
#
# Purpose: link intervention effects to the constraints they address, and judge
# where evidence is missing relative to how extensive each constraint is.
#
# For each constraint, three lines of evidence are combined:
#   1 Mechanism  : practices that DIRECTLY address it (constraint_links table)
#   2 Constraint : did those practices change the constraint indicator itself?
#                  (SOC for SOM depletion, soil water for moisture deficit,
#                   erosion/runoff for erosion)
#   3 Context    : were they tested where the constraint occurs, and is the
#                  crop-yield effect different there?
# plus the EXTENT of the constraint on Kenyan cropland (01_constraint_maps.R).
#
# Evidence level (DECISION: transparent, cumulative rules)
#   0  No direct evidence          : < MIN_STUDIES studies of practices directly addressing it
#   1  Yield effects only          : >= MIN_STUDIES crop-yield studies, no constraint-indicator estimate
#   2  Constraint indicator shown  : >= 1 practice family estimated on the constraint indicator
#   3  Context tested              : yield effect compared where the constraint is present vs absent
#                                    (>= 3 studies in each group, study-reported status)
#
# Gap type (needs the cropland extent from 01_constraint_maps.R)
#   Neglected            : severe on >= 20% of cropland and evidence level <= 1
#   Under-evidenced      : severe on 5-20% of cropland and evidence level <= 1
#   Limited extent       : severe on < 5% of cropland (few studies may be proportionate)
#   Evidence available   : evidence level >= 2
#   Not assessable       : no map indicator and no constraint-indicator outcome in ERA
#
# Inputs : outputs/prep/*.rds|csv, outputs/synthesis/6_2_*.csv,
#          outputs/maps/cropland_share_severe_national.csv (optional)
# Outputs: outputs/gaps/  tables and figures
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(stringr); library(purrr); library(tibble)
  library(metafor); library(clubSandwich); library(ggplot2); library(forcats)
})

# ---- Settings ----------------------------------------------------------------
PROJECT_DIR <- "."
SCRIPT_DIR  <- file.path(PROJECT_DIR, "scripts")   # folder holding 00_functions.R
OUT_DIR     <- file.path(PROJECT_DIR, "outputs")
PREP_DIR    <- file.path(OUT_DIR, "prep")
SYN_DIR     <- file.path(OUT_DIR, "synthesis")
MAPS_DIR    <- file.path(OUT_DIR, "maps")
GAP_DIR     <- file.path(OUT_DIR, "gaps")
dir.create(GAP_DIR, showWarnings = FALSE, recursive = TRUE)
STUDY_ID    <- "Code"
MIN_STUDIES <- 5
MIN_ES      <- 10
EXTENT_HIGH <- 20   # % of cropland severe: "extensive"
EXTENT_LOW  <- 5    # % of cropland severe: "limited extent"
source(file.path(SCRIPT_DIR, "00_functions.R"))

out <- function(f) file.path(GAP_DIR, f)
save_csv <- function(x, f) write.csv(x, out(f), row.names = FALSE, fileEncoding = "UTF-8")
save_plot <- function(p, f, w, h) ggsave(out(f), p, width = w, height = h, dpi = 400, bg = "white")

long  <- readRDS(file.path(PREP_DIR, "analytic_long.rds")); long$study <- long[[STUDY_ID]]
links <- read.csv(file.path(PREP_DIR, "constraint_links_mechanisms.csv"))
co_res <- read.csv(file.path(SYN_DIR, "6_2_effects_on_constraint_outcomes.csv"))
maps_file <- file.path(MAPS_DIR, "cropland_share_severe_national.csv")
extent <- if (file.exists(maps_file)) read.csv(maps_file) else NULL
if (is.null(extent)) message("Cropland extent not found: run 01_constraint_maps.R; gap types will read 'extent not computed'.")

# ---- Constraint framework ----------------------------------------------------
# All constraints in the conceptual framework, including those with no ERA
# practices, so that missing evidence is visible rather than silently absent.
framework <- tribble(
  ~constraint,                              ~map_key, ~constraint_outcome_domain,
  "Soil acidity",                           "ph",     NA,
  "SOM depletion",                          "som",    "Soil organic matter",
  "Soil moisture deficit",                  "rain",   "Soil water",
  "Water limitation (supply)",              "rain",   "Soil water",
  "Soil erosion and runoff",                "slope",  "Erosion and runoff",
  "Soil compaction and structure",          "bd",     NA,
  "Biological constraints (pests, weeds)",  NA,       "Pests and pathogens",
  "Salinity and sodicity",                  NA,       NA,
  "Waterlogging and poor drainage",         NA,       NA
)
no_indicator_note <- c(
  "Soil acidity" = "No soil pH or exchangeable Al outcome in the Kenya ERA data",
  "Soil compaction and structure" = "No bulk density, penetration resistance or aggregate stability outcome",
  "Salinity and sodicity" = "No practice or outcome in the Kenya ERA data",
  "Waterlogging and poor drainage" = "No practice or outcome in the Kenya ERA data")

solo_AB <- long %>% filter(practice_type == "Solo", str_detect(contrast_type, "^[AB]"))
direct  <- solo_AB %>% filter(link == "direct")


# ==============================================================================
# 7.1 Evidence volume for practices that directly address each constraint
# ==============================================================================
practices_by_constraint <- links %>% filter(link == "direct") %>%
  semi_join(long %>% distinct(base_practice), by = "base_practice") %>%
  left_join(long %>% distinct(base_practice, standardized_intervention), by = "base_practice") %>%
  group_by(constraint) %>%
  summarise(direct_practices = paste(sort(unique(standardized_intervention)), collapse = "; "), .groups = "drop")

volume <- direct %>% group_by(constraint) %>%
  summarise(studies_any_outcome = n_distinct(study),
            studies_crop_yield = n_distinct(study[Out.SubInd == "Crop Yield"]),
            comparisons_crop_yield = n_distinct(Index[Out.SubInd == "Crop Yield"]), .groups = "drop")

constraint_outcome_volume <- direct %>% inner_join(framework %>% select(constraint, constraint_outcome_domain),
                                                   by = c("constraint", "outcome_domain" = "constraint_outcome_domain")) %>%
  group_by(constraint) %>% summarise(studies_constraint_indicator = n_distinct(study), .groups = "drop")

# Best-supported constraint-indicator estimates (from 03_synthesis.R, 6.2)
co_txt <- co_res %>% filter(!is.na(pct)) %>%
  mutate(txt = sprintf("%s: %+.0f%% (%.0f to %.0f; %d studies)%s", intervention_family, pct, pct_lb, pct_ub, studies,
                       if_else(!is.na(p) & p < 0.05, "*", ""))) %>%
  group_by(constraint) %>% summarise(constraint_indicator_effects = paste(txt, collapse = "; "),
                                     n_estimates = n(), any_significant_gain = any(p < 0.05 & pct > 0), .groups = "drop")


# ==============================================================================
# 7.2 Context: tested where the constraint occurs? Yield effect present vs absent
# ==============================================================================
context_data <- function(tier) {
  keep <- if (tier == "study-reported") "study-reported" else "study-reported|spatial estimate"
  direct %>% filter(Out.SubInd == "Crop Yield", str_detect(coalesce(site_status, ""), keep)) %>%
    mutate(status = if_else(str_detect(site_status, "^present|^probable"), "present", "absent")) %>%
    distinct(Index, constraint, .keep_all = TRUE)
}
context <- map_dfr(c("study-reported", "study-reported or spatial"), function(tier) {
  context_data(tier) %>% group_by(constraint) %>% group_modify(~ status_test(.x)) %>% ungroup() %>% mutate(tier = tier)
})
save_csv(context, "7_2_context_test_by_tier.csv")

# Representativeness: share of studies at constraint-affected sites vs share of cropland affected
site_share <- direct %>% filter(Out.SubInd == "Crop Yield", str_detect(coalesce(site_status, ""), "study-reported|spatial")) %>%
  distinct(study, constraint, site_status) %>%
  mutate(present = str_detect(site_status, "^present|^probable")) %>%
  group_by(constraint, study) %>% summarise(present = any(present), .groups = "drop") %>%
  group_by(constraint) %>% summarise(pct_studies_at_constraint_sites = 100 * mean(present),
                                     studies_with_site_status = n(), .groups = "drop")


# ==============================================================================
# 7.3 Constraint evidence profile (the central table)
# ==============================================================================
ext_tab <- if (!is.null(extent)) extent %>% select(map_key = key, pct_cropland_severe) else
  tibble(map_key = character(), pct_cropland_severe = numeric())

ctx_primary <- context %>% filter(tier == "study-reported") %>%
  transmute(constraint, studies_present, studies_absent, context_tested = is.na(note) | str_detect(note, "caution"),
            context_effect = if_else(context_tested,
              sprintf("%+.0f%% (%.0f to %.0f), P = %.2f", diff_pct_present_vs_absent, diff_lb, diff_ub, p), note))
ctx_sens <- context %>% filter(tier != "study-reported") %>%
  transmute(constraint, context_effect_incl_spatial = if_else(is.na(note) | str_detect(note, "caution"),
              sprintf("%+.0f%% (%.0f to %.0f), P = %.2f; %d vs %d studies", diff_pct_present_vs_absent, diff_lb, diff_ub, p,
                      studies_present, studies_absent), note))

profile <- framework %>%
  left_join(practices_by_constraint, by = "constraint") %>%
  left_join(volume, by = "constraint") %>%
  left_join(constraint_outcome_volume, by = "constraint") %>%
  left_join(co_txt, by = "constraint") %>%
  left_join(ctx_primary, by = "constraint") %>% left_join(ctx_sens, by = "constraint") %>%
  left_join(site_share, by = "constraint") %>%
  left_join(ext_tab, by = "map_key") %>%
  mutate(across(c(studies_any_outcome, studies_crop_yield, comparisons_crop_yield, studies_constraint_indicator), ~ coalesce(.x, 0L)),
         context_tested = coalesce(context_tested, FALSE),
         evidence_level = case_when(
           studies_any_outcome < MIN_STUDIES ~ 0L,
           context_tested & coalesce(n_estimates, 0L) > 0 ~ 3L,
           context_tested ~ 3L,
           coalesce(n_estimates, 0L) > 0 ~ 2L,
           studies_crop_yield >= MIN_STUDIES ~ 1L,
           TRUE ~ 0L),
         evidence_label = c("0: no direct evidence", "1: yield effects only", "2: constraint indicator shown",
                            "3: context tested")[evidence_level + 1],
         constraint_indicator_effects = coalesce(constraint_indicator_effects,
           if_else(!is.na(no_indicator_note[constraint]), no_indicator_note[constraint],
                   if_else(studies_constraint_indicator > 0, sprintf("%d studies; too few for an estimate", studies_constraint_indicator),
                           "No studies on the constraint indicator"))),
         representation_ratio = pct_studies_at_constraint_sites / pct_cropland_severe,
         gap_type = case_when(
           is.na(map_key) & is.na(constraint_outcome_domain) ~ "Not assessable with these data",
           evidence_level >= 2 ~ "Evidence available",
           is.na(map_key) ~ "Limited evidence; extent not mappable",
           is.na(pct_cropland_severe) ~ "Extent not computed",
           pct_cropland_severe >= EXTENT_HIGH ~ "Neglected (extensive, little evidence)",
           pct_cropland_severe >= EXTENT_LOW ~ "Under-evidenced",
           TRUE ~ "Limited extent")) %>%
  select(constraint, pct_cropland_severe, direct_practices, studies_any_outcome, studies_crop_yield,
         studies_constraint_indicator, constraint_indicator_effects, studies_present, studies_absent,
         context_effect, context_effect_incl_spatial, pct_studies_at_constraint_sites, representation_ratio,
         evidence_level, evidence_label, gap_type)
save_csv(profile, "7_3_constraint_evidence_profile.csv")
print(profile %>% select(constraint, pct_cropland_severe, studies_crop_yield, studies_constraint_indicator,
                         evidence_label, gap_type), width = 200)


# ==============================================================================
# 7.4 Other gap dimensions: outcomes, crops and agroecological zones
# ==============================================================================
# Family x outcome domain (solo, A and B): studies per cell
gap_outcome <- solo_AB %>% distinct(Index, study, intervention_family, outcome_domain) %>%
  group_by(intervention_family, outcome_domain) %>% summarise(studies = n_distinct(study), .groups = "drop") %>%
  complete(intervention_family, outcome_domain, fill = list(studies = 0L))
save_csv(gap_outcome, "7_4a_gap_family_x_outcome.csv")

gap_crop <- solo_AB %>% filter(Out.SubInd == "Crop Yield") %>% distinct(study, Product.Simple, intervention_family) %>%
  count(Product.Simple, intervention_family, name = "studies") %>%
  group_by(Product.Simple) %>% mutate(total = sum(studies)) %>% ungroup() %>% arrange(desc(total))
save_csv(gap_crop, "7_4b_gap_crops.csv")

gap_aez <- direct %>% distinct(study, constraint, AEZ16simple) %>% count(constraint, AEZ16simple, name = "studies") %>%
  complete(constraint, AEZ16simple, fill = list(studies = 0L))
save_csv(gap_aez, "7_4c_gap_constraint_x_aez.csv")


# ==============================================================================
# 7.5 FIGURES
# ==============================================================================
# Evidence ladder: one row per constraint, one column per line of evidence
ladder <- profile %>% transmute(
  constraint,
  `Extent on cropland` = if_else(is.na(pct_cropland_severe), "not mapped", sprintf("%.0f%%", pct_cropland_severe)),
  `Yield studies (direct practices)` = as.character(studies_crop_yield),
  `Constraint indicator` = if_else(studies_constraint_indicator > 0,
    sprintf("%d %s", studies_constraint_indicator, if_else(studies_constraint_indicator == 1, "study", "studies")), "none"),
  `Context test` = case_when(coalesce(studies_present, 0L) + coalesce(studies_absent, 0L) == 0 ~ "none",
                             TRUE ~ sprintf("%d vs %d studies", coalesce(studies_present, 0L), coalesce(studies_absent, 0L))),
  `Gap type` = gap_type, evidence_level) %>%
  pivot_longer(-c(constraint, evidence_level), names_to = "line", values_to = "label") %>%
  mutate(line = factor(line, levels = c("Extent on cropland", "Yield studies (direct practices)", "Constraint indicator",
                                        "Context test", "Gap type")),
         constraint = fct_reorder(constraint, evidence_level),
         fill = case_when(line == "Gap type" ~ label,
                          label %in% c("none", "0", "not mapped") ~ "absent",
                          TRUE ~ "present"))
g <- ggplot(ladder, aes(line, constraint, fill = fill)) +
  geom_tile(colour = "white", linewidth = 1.2) +
  geom_text(aes(label = str_wrap(label, 18)), size = 3, lineheight = 0.9) +
  scale_fill_manual(values = c(present = "#d9ead3", absent = "#f2f2f2",
                               "Evidence available" = "#93c47d", "Neglected (extensive, little evidence)" = "#e06666",
                               "Under-evidenced" = "#f6b26b", "Limited extent" = "#cfe2f3",
                               "Not assessable with these data" = "#d9d9d9", "Extent not computed" = "#fff2cc",
                               "Limited evidence; extent not mappable" = "#fce5cd"),
                    guide = "none") +
  scale_x_discrete(position = "top", labels = function(x) str_wrap(x, 14)) +
  labs(x = NULL, y = NULL, caption = "Direct practices: those acting on the constraint itself. Context test: studies at sites where the constraint is present vs absent (study-reported).") +
  theme_minimal(base_size = 11) + theme(panel.grid = element_blank(), axis.text.x = element_text(face = "bold"))
save_plot(g, "Fig_constraint_evidence_ladder.png", 11, 5.5)

# Evidence gap map: family x outcome domain (studies)
g2 <- ggplot(gap_outcome, aes(outcome_domain, intervention_family, fill = pmin(studies, 30))) +
  geom_tile(colour = "white") +
  geom_text(aes(label = if_else(studies > 0, as.character(studies), "")), size = 3) +
  scale_fill_gradient(low = "#f7fcf5", high = "#238b45", name = "Studies", breaks = c(0, 10, 20, 30),
                      labels = c("0", "10", "20", "30+")) +
  labs(x = NULL, y = NULL, caption = "Single-practice treatments, contrast types A and B. Blank = no studies.") +
  theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
save_plot(g2, "Fig_gap_map_family_x_outcome.png", 10, 6)

message("Done: ", normalizePath(GAP_DIR))
