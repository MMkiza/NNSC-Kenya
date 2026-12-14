# ==============================================================================
# 02_prepare_evidence.R
# Kenya evidence synthesis on non-nutrient soil constraints
# Stage 3-4: data validation, screening, contrast typing, classification,
# outcome harmonisation, constraint attribution and effect sizes.
#
# Author : Mordecai Mkiza (ABC/CIAT); methodological review with Claude
#
# This script replaces Sections 3 and 6 of the main script and the data
# preparation part of the meta-analysis script, so that ONE dataset feeds every
# later analysis. It runs on the raw Kenya ERA extract (era_ke.csv) or on the
# full ERA compilation (ERA_Compiled.csv / .parquet), and needs no spatial
# downloads. Site values from the constraint rasters (01_constraint_maps.R) are
# used if they exist, otherwise that tier is skipped.
#
# Every row keeps its ERA `Index`, so every analytical category can be traced
# back to the original record. Every exclusion is logged with its reason.
#
# OUTPUTS (OUT_DIR/prep/)
#   analytic_obs.rds / .csv      one row per included observation (comparison)
#   analytic_long.rds            one row per observation x practice x constraint
#   exclusion_log.csv            every excluded row and why
#   qa_*.csv                     checks described in each section
#
# Lines tagged "DECISION:" record analytical choices; "CHECK:" are validation
# outputs that must be inspected; "GATE:" must return zero rows.
# ==============================================================================


# ==============================================================================
# P0. SETUP
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(stringr); library(tibble); library(purrr)
})

# ---- Settings (edit) ---------------------------------------------------------
PROJECT_DIR <- "."
OUT_DIR     <- file.path(PROJECT_DIR, "outputs")
PREP_DIR    <- file.path(OUT_DIR, "prep")
dir.create(PREP_DIR, showWarnings = FALSE, recursive = TRUE)

# Input: EITHER the full ERA compilation OR the Kenya extract.
ERA_INPUT   <- file.path(PROJECT_DIR, "data", "era_ke.csv")   # or "ERA_Compiled.csv" / ".parquet"
COUNTRY     <- "Kenya"
STUDY_ID    <- "Code"
CONSTRAINT_RASTER_DIR <- file.path(OUT_DIR, "constraint_layers")  # from 01_constraint_maps.R (optional)

# DECISION: thresholds for "constraint present" at a site (same as the maps)
THR <- list(ph = 5.5,            # pH(H2O) below this = acidic
            soc_pct = 2 / 1.724, # SOC (%) below this = SOM < 2%
            sand = 50,           # sand (%) above this = low water-holding capacity
            map_mm = 800,        # mean annual rainfall below this = moisture-limited climate
            bd = 1.45,           # bulk density (g cm-3) above this = compaction risk
            slope = 5)           # slope (deg) above this = erosion risk
# DECISION: errors reported without a stated type (1,568 rows, 31 studies for
# crop yield alone). Their raw error/mean ratio (median ~0.21) matches reported
# SDs (~0.18), not SEs (~0.09), so treating them as SE inflated CVs about two-fold.
# Primary: they are NOT used to estimate pooled CVs ("exclude"); the observations
# themselves stay in the analysis. Sensitivity: "SD" or "SE".
ERR_UNKNOWN_AS <- "exclude"      # "exclude", "SD" or "SE"
CV_MAX         <- 1.5            # CVs above this are treated as recording errors
MIN_SD_OBS     <- 3              # SD-reporting observations needed to pool a CV

out <- function(f) file.path(PREP_DIR, f)
save_csv <- function(x, f) write.csv(x, out(f), row.names = FALSE, fileEncoding = "UTF-8")
gate <- function(df, msg) { if (nrow(df)) { print(df); warning("GATE FAILED: ", msg, call. = FALSE) }; invisible(df) }
fix_utf8 <- function(x) {
  bad <- !is.na(x) & !validUTF8(x)
  if (any(bad)) x[bad] <- iconv(x[bad], from = "latin1", to = "UTF-8", sub = "")
  Encoding(x) <- "UTF-8"; x
}
NUTRIENT_RX <- "^Inputs (N|P|K|Urea|Micro)$"

# Exclusion log: every removal goes through drop_rows()
excl <- list()
drop_rows <- function(df, cond, reason) {
  cond <- coalesce(cond, FALSE)
  if (any(cond)) excl[[length(excl) + 1]] <<- tibble(Index = df$Index[cond], Code = df[[STUDY_ID]][cond], reason = reason)
  message(sprintf("%-60s %6d rows removed", reason, sum(cond)))
  df[!cond, , drop = FALSE]
}


# ==============================================================================
# P1. LOAD
# ==============================================================================
# readr handles embedded quotes and line breaks in ERA text fields more reliably
# than read.csv (which silently stopped early on this file in testing).
raw <- if (grepl("\\.parquet$", ERA_INPUT)) arrow::read_parquet(ERA_INPUT) else
  readr::read_csv(ERA_INPUT, locale = readr::locale(encoding = "latin1"), guess_max = 50000,
                  show_col_types = FALSE, progress = FALSE)
stopifnot(nrow(readr::problems(raw)) == 0 || is.data.frame(raw))
raw <- raw %>% as.data.frame() %>% filter(Country == COUNTRY) %>%
  mutate(across(where(is.character), ~ na_if(trimws(fix_utf8(.x)), "")))

need <- c(STUDY_ID, "Index", "Site.ID", "SubPrName", "SubPrName.Base", "CID", "TID", "C.Descrip",
          "T.Descrip", "MeanC", "MeanT", "MeanC.Error", "MeanT.Error", "Mean.Error.Type", "Rep",
          "Units", "yi", "pc", "Out.Pillar", "Out.SubPillar", "Out.Ind", "Out.SubInd", "Product",
          "Product.Simple", "Tree", "M.Year", "Season.Start", "EU", "Site.Type", "AEZ5", "AEZ16simple",
          "Latitude", "Longitude", "Soil.pH", "Soil.pH.Method", "SOC", "SOC.Unit", "Soil.Texture",
          "CLY", "SND", "Mean.Annual.Precip", "MAP", "T.NI", "C.NI", "T.NO", "C.NO", "Date")
miss <- setdiff(need, names(raw)); if (length(miss)) stop("Missing columns: ", paste(miss, collapse = ", "))
stopifnot(!anyDuplicated(raw$Index))
message(sprintf("Loaded %d observations, %d studies, %d sites", nrow(raw), n_distinct(raw[[STUDY_ID]]), n_distinct(raw$Site.ID)))


# ==============================================================================
# P2. VALIDATION AND CLEANING (Module 1)
# ==============================================================================
d <- raw %>%
  mutate(across(c(MeanC, MeanT, MeanC.Error, MeanT.Error, Rep, yi, pc, Soil.pH, SOC, CLY, SND,
                  Mean.Annual.Precip, MAP, T.NI, C.NI, T.NO, C.NO), ~ suppressWarnings(as.numeric(.x))))

# 2.1 Placeholder codes (999999 etc.) -> NA
ph_cols <- c("T.NI", "C.NI", "T.NO", "C.NO", "MAP", "Rep", "MeanC", "MeanT")
qa_placeholders <- map_dfr(ph_cols, ~ tibble(column = .x, n_999999 = sum(d[[.x]] >= 99999, na.rm = TRUE)))
d <- d %>% mutate(across(all_of(c("T.NI", "C.NI", "T.NO", "C.NO", "MAP")), ~ if_else(.x >= 99999, NA_real_, .x)))
save_csv(qa_placeholders, "qa_placeholders.csv")

# 2.2 Non-field settings (DECISION: exclude greenhouse/pot trials and interview-based records)
d <- drop_rows(d, d$Site.Type %in% c("Greenhouse", "Farmer Interviews", "Survey"),
               "Not a field experiment (greenhouse, interview or survey)")

# 2.3 Exact duplicate comparisons (same study, site, arms, outcome, product, time and means)
dup_key <- c(STUDY_ID, "Site.ID", "CID", "TID", "Out.SubInd", "Product", "M.Year", "Season.Start", "EU",
             "Units", "MeanC", "MeanT")
d <- drop_rows(d, duplicated(d[dup_key]), "Exact duplicate of another comparison")

# 2.4 Means: both required and positive for a response ratio (kept for coverage, flagged)
d <- d %>% mutate(rr_computable = !is.na(MeanC) & !is.na(MeanT) & MeanC > 0 & MeanT > 0)

# 2.5 Error type harmonisation
# DECISION: grouped SE/SEM are SEs pooled across treatments -> treated as SE;
# SED (standard error of a difference) is converted assuming equal n and
# variance (SD = SED * sqrt(n/2)); errors with no stated type follow ERR_UNKNOWN_AS.
d <- d %>% mutate(
  err_type = case_when(
    is.na(MeanT.Error) | is.na(MeanC.Error)            ~ "none",
    str_detect(coalesce(Mean.Error.Type, ""), "SED")         ~ "SED",
    str_detect(coalesce(Mean.Error.Type, ""), "^SD")         ~ "SD",
    str_detect(coalesce(Mean.Error.Type, ""), "SE|SEM")      ~ "SE",
    is.na(Mean.Error.Type)                             ~ paste0("unknown->", ERR_UNKNOWN_AS),
    TRUE                                               ~ "other"),
  sd_T = case_when(err_type %in% c("SD", "unknown->SD") ~ MeanT.Error,
                   err_type %in% c("SE", "unknown->SE") ~ MeanT.Error * sqrt(Rep),
                   err_type == "SED" ~ MeanT.Error * sqrt(Rep / 2)),
  sd_C = case_when(err_type %in% c("SD", "unknown->SD") ~ MeanC.Error,
                   err_type %in% c("SE", "unknown->SE") ~ MeanC.Error * sqrt(Rep),
                   err_type == "SED" ~ MeanC.Error * sqrt(Rep / 2)),
  rep_flag = case_when(is.na(Rep) ~ "missing", Rep < 2 ~ "single replicate", TRUE ~ "ok"))

# 2.6 Unit and currency flags (lnRR is unit-free; units matter only for screening)
d <- d %>% mutate(unit_flag = case_when(
  str_detect(coalesce(Units, ""), "RMB|CNY|INR") ~ "foreign currency (check record)",
  is.na(Units) ~ "units missing", TRUE ~ "ok"))

# 2.7 Text fields with values clearly from other studies
qa_text <- d %>% filter(str_detect(coalesce(SOC.Unit, ""), "[A-Za-z]{4,}") & !SOC.Unit %in% c("g/kg", "mg/g")) %>%
  count(.data[[STUDY_ID]], SOC.Unit, name = "rows")
save_csv(qa_text, "qa_suspect_text_fields.csv")

# CHECK: data-quality summary
qa_validation <- d %>% summarise(
  rows = n(), studies = n_distinct(.data[[STUDY_ID]]),
  rr_not_computable = sum(!rr_computable),
  with_errors = sum(err_type != "none"),
  err_unknown_type = sum(str_detect(err_type, "unknown")),
  err_SED = sum(err_type == "SED"),
  single_replicate = sum(rep_flag == "single replicate"),
  foreign_currency = sum(unit_flag != "ok" & unit_flag != "units missing"))
print(qa_validation); save_csv(qa_validation, "qa_validation_summary.csv")
chk <- d$rr_computable & !is.na(d$yi)
stopifnot(all(abs(d$yi[chk] - log(d$MeanT[chk] / d$MeanC[chk])) < 1e-8))   # ERA yi = ln(T/C)


# ==============================================================================
# P3. SCREENING AND PRACTICE CLASSIFICATION
# ==============================================================================
# ERA encodes each comparison in two fields:
#   SubPrName      practices in the TREATMENT arm only  -> the contrast tested
#   SubPrName.Base practices common to BOTH arms        -> the background
# Both are decomposed into atomic practice tags.
decompose <- function(x) {
  tibble(name = unique(na.omit(x))) %>%
    mutate(component = name) %>% separate_rows(component, sep = "-") %>%
    mutate(component = str_trim(str_replace(component, "^AgrFor", "AgFor")),
           base_practice = str_trim(str_remove(component, "\\(.*\\)"))) %>%
    distinct(name, base_practice)
}

practice_scope_lookup <- tribble(
  ~base_practice,       ~scope_category, ~supplies_nutrients,
  "Inputs N", "nutrient_only", TRUE,  "Inputs P", "nutrient_only", TRUE,  "Inputs K", "nutrient_only", TRUE,
  "Inputs Urea", "nutrient_only", TRUE, "Inputs Micro", "nutrient_only", TRUE,
  "Inputs Manure", "non_nutrient", TRUE, "Inputs Compost", "non_nutrient", TRUE, "pH", "non_nutrient", FALSE,
  "Green Manure", "non_nutrient", TRUE, "Residue Incorp", "non_nutrient", TRUE, "Residue Unkn", "non_nutrient", TRUE,
  "Water Tanks", "non_nutrient", FALSE, "Rotation", "non_nutrient", FALSE, "AgFor Alley", "non_nutrient", TRUE,
  "AgFor Prune", "non_nutrient", TRUE, "AgFor Prune Incorp", "non_nutrient", TRUE, "AgFor Prune Mulch", "non_nutrient", TRUE,
  "AgFor Fallow", "non_nutrient", TRUE, "AgFor Other", "non_nutrient", TRUE, "Imp Fallow", "non_nutrient", TRUE,
  "MinTill", "non_nutrient", FALSE, "NoTill", "non_nutrient", FALSE, "Mulch", "non_nutrient", FALSE,
  "Plastic Mulch", "non_nutrient", FALSE, "Grazing Controlled", "non_nutrient", FALSE, "Ridge & Furrow", "non_nutrient", FALSE,
  "Tied Ridges", "non_nutrient", FALSE, "Zai Pits", "non_nutrient", FALSE, "Planting Basins", "non_nutrient", FALSE,
  "Intercrop", "non_nutrient", FALSE, "Grass Strips", "non_nutrient", FALSE, "Hedge", "non_nutrient", FALSE,
  "Terraces", "non_nutrient", FALSE, "Trench", "non_nutrient", FALSE, "Dam", "non_nutrient", FALSE,
  "Irrigation Supp", "non_nutrient", FALSE, "Irrigation Deficit", "non_nutrient", FALSE, "Biochar", "non_nutrient", TRUE,
  "Seed Improv", "background_variety", FALSE, "Seed Drought", "background_variety", FALSE,
  "Cookstove Improv", "out_of_scope", FALSE, "Cookstove Switch", "out_of_scope", FALSE,
  "Feed AgFor", "out_of_scope", FALSE, "Feed Concentrates", "out_of_scope", FALSE, "Feed Crop", "out_of_scope", FALSE,
  "Feed Manure", "out_of_scope", FALSE, "Feed NonCrop", "out_of_scope", FALSE, "Feed Other", "out_of_scope", FALSE,
  "Feed Mech Process", "out_of_scope", FALSE, "Breed Impr", "out_of_scope", FALSE,
  "Storage Impr Chem", "out_of_scope", FALSE, "Storage Impr Phys", "out_of_scope", FALSE,
  "Bunds", "non_nutrient", FALSE,
  "Breed Hybrid", "out_of_scope", FALSE, "Feed Chem Process", "out_of_scope", FALSE,
  "Silvopastoral", "out_of_scope", FALSE, "Pasture Impr", "out_of_scope", FALSE,
  "Grazing Cut & Carry", "out_of_scope", FALSE
)
# DECISION: pasture, silvopastoral and cut-and-carry systems are livestock/forage
# management and are out of scope for cropland soil constraints.
# Note: improved seed is out of scope as a TREATMENT (genetics) but harmless as a
# shared background; "background_variety" handles both roles below.

trt_tags  <- decompose(d$SubPrName)      %>% left_join(practice_scope_lookup, by = "base_practice")
base_tags <- decompose(d$SubPrName.Base) %>% left_join(practice_scope_lookup, by = "base_practice")
gate(bind_rows(trt_tags, base_tags) %>% filter(is.na(scope_category)) %>% distinct(base_practice),
     "practice tags missing from practice_scope_lookup")

trt_summary <- trt_tags %>% group_by(SubPrName = name) %>% summarise(
  n_nonnutrient   = n_distinct(base_practice[scope_category %in% "non_nutrient"]),
  trt_adds_fert   = any(scope_category %in% "nutrient_only"),
  trt_out_of_scope = any(scope_category %in% c("out_of_scope", "background_variety")),
  practice_supplies_nutrients = any(supplies_nutrients & scope_category %in% "non_nutrient"),
  .groups = "drop")
base_summary <- base_tags %>% group_by(SubPrName.Base = name) %>% summarise(
  base_fert        = any(scope_category %in% "nutrient_only"),
  base_nonnutrient = any(scope_category %in% "non_nutrient"),
  .groups = "drop")

d <- d %>% left_join(trt_summary, by = "SubPrName") %>% left_join(base_summary, by = "SubPrName.Base") %>%
  mutate(across(c(n_nonnutrient), ~ coalesce(.x, 0L)),
         across(c(trt_adds_fert, trt_out_of_scope, practice_supplies_nutrients, base_fert, base_nonnutrient), ~ coalesce(.x, FALSE)))

# Screening, in a fixed order (each step logged)
d <- drop_rows(d, is.na(d$SubPrName), "No treatment practice recorded")
d <- drop_rows(d, is.na(d$Out.SubInd), "Outcome not recorded")
d <- drop_rows(d, d$n_nonnutrient == 0 & d$trt_out_of_scope, "Outside soil management (genetics, livestock, energy, storage)")
d <- drop_rows(d, d$n_nonnutrient == 0, "Nutrient/fertiliser management only")
# DECISION: a non-nutrient practice tested together with an out-of-scope practice
# (e.g. mulch + improved seed in the treatment only) cannot be attributed to the practice.
d <- drop_rows(d, d$trt_out_of_scope, "Practice confounded with an out-of-scope change (e.g. new variety)")


# ==============================================================================
# P4. CONTRAST TYPES (treatment-control definition)
# ==============================================================================
# DECISION: contrast types answer different questions and are never pooled.
#   A  Practice alone          : only the practice differs; no fertiliser in either arm
#   B  Practice + fertiliser bg: only the practice differs; fertiliser in BOTH arms
#   C  Practice + fertiliser   : treatment adds the practice AND fertiliser (package)
# Background non-nutrient practices (e.g. both arms mulched) are flagged, not a type.
d <- d %>% mutate(
  contrast_type = case_when(
    trt_adds_fert  ~ "C: practice + fertiliser vs control",
    base_fert      ~ "B: practice added to fertilised system",
    TRUE           ~ "A: practice alone (no fertiliser)"),
  background_practice = base_nonnutrient,
  practice_type = if_else(n_nonnutrient == 1, "Solo", "Combination"))

# Shared-control groups: comparisons that reuse the same control mean
d <- d %>% mutate(control_group = paste(.data[[STUDY_ID]], Site.ID, CID, Out.SubInd, Product, M.Year,
                                        Season.Start, EU, Units, sep = "|")) %>%
  group_by(control_group) %>% mutate(n_sharing_control = n_distinct(TID)) %>% ungroup()

# 4b. Cross-check the coded contrast against the free-text arm descriptions
# (C.Descrip, T.Descrip). The codes define the contrast; the text is used to flag
# records for manual verification, never to overwrite the codes silently.
# In ERA descriptions, "..." joins several treatments that were combined into one
# arm, "***" separates intercrop components and ">>" a sequence of seasons
# (check against the ERA data-extraction guide).
fert_mention <- regex("NPK|\\bDAP\\b|\\bCAN\\b|\\bTSP\\b|\\bSSP\\b|urea|fertili[sz]|\\b[1-9][0-9]* ?kg ?N\\b|\\+ ?[1-9][0-9]* ?N\\b", ignore_case = TRUE)
no_input     <- regex("no input|no fert|zero fert|unfertili[sz]|without fert|\\b0 ?N\\b|absolute control", ignore_case = TRUE)
d <- d %>% mutate(
  ctrl_aggregated = str_detect(coalesce(C.Descrip, ""), fixed("...")),
  text_flag = case_when(
    ctrl_aggregated ~ "control combines several treatments",
    base_fert & str_detect(coalesce(C.Descrip, ""), no_input) &
      !str_detect(coalesce(C.Descrip, ""), regex("[1-9][0-9]* ?(P|K)\\b|\\+ ?P|\\+ ?K", ignore_case = TRUE)) ~
      "codes: fertiliser in both arms; control text: no input",
    !trt_adds_fert & !base_fert & str_detect(coalesce(T.Descrip, ""), fert_mention) &
      !str_detect(coalesce(T.Descrip, ""), no_input) ~ "treatment text mentions fertiliser not in the codes",
    TRUE ~ NA_character_))
qa_text_check <- d %>% filter(!is.na(text_flag)) %>%
  group_by(.data[[STUDY_ID]], text_flag, C.Descrip, T.Descrip, SubPrName, SubPrName.Base) %>%
  summarise(obs = n(), .groups = "drop") %>% arrange(text_flag, .data[[STUDY_ID]])
save_csv(qa_text_check, "qa_text_code_check.csv")   # CHECK: verify these studies against the papers
print(qa_text_check %>% group_by(text_flag) %>% summarise(studies = n_distinct(.data[[STUDY_ID]]), obs = sum(obs)))

qa_contrast <- d %>% group_by(contrast_type, practice_type) %>%
  summarise(obs = n(), studies = n_distinct(.data[[STUDY_ID]]), .groups = "drop")
print(qa_contrast); save_csv(qa_contrast, "qa_contrast_types.csv")


# ==============================================================================
# P5. INTERVENTION CLASSIFICATION (Module 3)
# ==============================================================================
intervention_lookup <- tribble(
  ~base_practice,       ~standardized_intervention,              ~intervention_family,
  "Mulch",              "Organic mulching",                      "Soil cover and mulching",
  "Plastic Mulch",      "Plastic mulching",                      "Soil cover and mulching",
  "Residue Incorp",     "Crop residue incorporation",            "Crop residue management",
  "Residue Unkn",       "Crop residue retention (fate unclear)", "Crop residue management",
  "MinTill",            "Minimum tillage",                       "Reduced and zero tillage",
  "NoTill",             "Zero tillage",                          "Reduced and zero tillage",
  "Terraces",           "Terracing",                             "Physical soil and water conservation",
  "Bunds",              "Soil and stone bunds",                  "Physical soil and water conservation",
  "Grass Strips",       "Contour grass strips",                  "Physical soil and water conservation",
  "Trench",             "Infiltration trenches",                 "Physical soil and water conservation",
  "Hedge",              "Hedgerow barriers",                     "Physical soil and water conservation",
  "Ridge & Furrow",     "Ridge and furrow",                      "In-field water harvesting",
  "Tied Ridges",        "Tied ridging",                          "In-field water harvesting",
  "Zai Pits",           "Zai pits",                              "In-field water harvesting",
  "Planting Basins",    "Planting basins",                       "In-field water harvesting",
  "Water Tanks",        "Water storage tanks",                   "Supplementary water supply",
  "Dam",                "Small-scale dams",                      "Supplementary water supply",
  "Irrigation Supp",    "Supplemental irrigation",               "Supplementary water supply",
  "Irrigation Deficit", "Deficit irrigation",                    "Supplementary water supply",
  "AgFor Alley",        "Alley cropping",                        "Agroforestry: alley cropping",
  "AgFor Prune",        "Tree prunings (unspecified use)",       "Agroforestry: biomass transfer",
  "AgFor Prune Incorp", "Tree prunings incorporated",            "Agroforestry: biomass transfer",
  "AgFor Prune Mulch",  "Tree prunings as mulch",                "Agroforestry: biomass transfer",
  "AgFor Fallow",       "Tree fallow",                           "Improved fallows",
  "Imp Fallow",         "Improved (non-tree) fallow",            "Improved fallows",
  "AgFor Other",        "Unspecified agroforestry",              "Agroforestry: unspecified",
  "Rotation",           "Crop rotation",                         "Crop diversification",
  "Intercrop",          "Intercropping",                         "Crop diversification",
  "Inputs Manure",      "Manure application",                    "Organic amendments",
  "Inputs Compost",     "Compost application",                   "Organic amendments",
  "Green Manure",       "Green manuring",                        "Organic amendments",
  "Biochar",            "Biochar application",                   "Organic amendments",
  "pH",                 "Liming",                                "Soil acidity management",
  "Grazing Controlled", "Controlled grazing",                    "Grazing management"
)
# DECISIONS on families (changes from the previous version):
#  - Agroforestry is split: biomass transfer (prunings carried to the field) is
#    mainly a nutrient/organic input; alley cropping is an in-field tree system;
#    fallows are a separate rotation phase. A treatment that contains alley
#    cropping keeps all its tree tags under "alley cropping" (no double counting).
#  - Residue management is separated from mulching (different main mechanism).
#  - Water harvesting in the field (soil moisture) is separated from supplying
#    external water (irrigation, tanks, dams), which addresses water limitation,
#    not a soil property.

long <- d %>%
  select(Index, SubPrName) %>%
  inner_join(trt_tags %>% filter(scope_category == "non_nutrient") %>% select(SubPrName = name, base_practice),
             by = "SubPrName", relationship = "many-to-many") %>%
  left_join(intervention_lookup, by = "base_practice") %>%
  group_by(Index) %>%
  mutate(has_alley = any(base_practice == "AgFor Alley"),
         intervention_family = if_else(has_alley & str_detect(base_practice, "^AgFor Prune"),
                                       "Agroforestry: alley cropping", intervention_family)) %>%
  ungroup() %>% select(-has_alley)
gate(long %>% filter(is.na(intervention_family)) %>% distinct(base_practice), "practices without a family")

# Agroforestry: configuration, tree species and the product measured
qa_agroforestry <- d %>% filter(Index %in% long$Index[str_detect(long$intervention_family, "Agroforestry|fallow")]) %>%
  left_join(long %>% filter(str_detect(intervention_family, "Agroforestry|fallow")) %>%
              distinct(Index, intervention_family), by = "Index") %>%
  group_by(intervention_family, Out.SubInd, Product.Simple) %>%
  summarise(obs = n(), studies = n_distinct(.data[[STUDY_ID]]),
            trees = paste(head(sort(unique(na.omit(Tree))), 4), collapse = "; "),
            pct_with_fertiliser = round(100 * mean(trt_adds_fert)), .groups = "drop") %>%
  arrange(intervention_family, desc(obs))
save_csv(qa_agroforestry, "qa_agroforestry_configurations.csv")


# ==============================================================================
# P6. OUTCOME FRAMEWORK (Module 5)
# ==============================================================================
# DECISION: outcome domains follow the soil processes and performance dimensions
# that the constraints affect. `benefit` = +1 if higher is better, -1 if lower is
# better, NA if the direction depends on context (excluded from direction-based
# summaries but kept for coverage).
outcome_lookup <- tribble(
  ~Out.SubInd,                                   ~outcome_domain,                 ~benefit,
  "Crop Yield",                                  "Crop productivity",             1,
  "Biomass Yield",                               "Crop productivity",             1,
  "Crop Residue Yield",                          "Crop productivity",             1,
  "Land Equivalent Ratio",                       "Crop productivity",             1,
  "Soil Moisture",                               "Soil water",                    1,
  "Infiltration Rate",                           "Soil water",                    1,
  "Erosion",                                     "Erosion and runoff",           -1,
  "Runoff",                                      "Erosion and runoff",           -1,
  "Soil Organic Carbon",                         "Soil organic matter",           1,
  "Soil Organic Carbon (Change)",                "Soil organic matter",           1,
  "Soil Carbon Stocks",                          "Soil organic matter",           1,
  "Soil Organic Matter",                         "Soil organic matter",           1,
  "Soil Nitrogen",                               "Soil fertility (chemical)",     1,
  "Soil Total Nitrogen",                         "Soil fertility (chemical)",     1,
  "Soil Available Nitrogen",                     "Soil fertility (chemical)",     1,
  "Soil NH4",                                    "Soil fertility (chemical)",     1,
  "Soil NO3",                                    "Soil fertility (chemical)",    NA,
  "Effective Cation Exchange Capacity",          "Soil fertility (chemical)",     1,
  "Beneficial Organisms",                        "Soil biology and biodiversity", 1,
  "Biodiversity",                                "Soil biology and biodiversity", 1,
  "Pest & Pathogen (Numbers)",                   "Pests and pathogens",          -1,
  "Water Use Efficiency",                        "Resource-use efficiency",       1,
  "Water Use",                                   "Resource-use efficiency",      NA,
  "Nitrogen Use Efficiency (ARE AGB)",           "Resource-use efficiency",       1,
  "Nitrogen Use Efficiency (ARE Product)",       "Resource-use efficiency",       1,
  "Nitrogen Use Efficiency (ARE Unspecificed)",  "Resource-use efficiency",       1,
  "Nitrogen Agronomic Efficiency",               "Resource-use efficiency",       1,
  "Phosphorus Use Efficiency (ARE AGB)",         "Resource-use efficiency",       1,
  "Phosphorus Use Efficiency (ARE Product)",     "Resource-use efficiency",       1,
  "Phosphorus Use Efficiency (ARE Unspecified)", "Resource-use efficiency",       1,
  "Phosphorus Agronomic Efficiency",             "Resource-use efficiency",       1,
  "Gross Margin",                                "Economic returns",              1,
  "Gross Return",                                "Economic returns",              1,
  "Net Return",                                  "Economic returns",              1,
  "Net Present Value",                           "Economic returns",              1,
  "Benefit Cost Ratio (GRVC)",                   "Economic returns",              1,
  "Benefit Cost Ratio (GRTC)",                   "Economic returns",              1,
  "Benefit Cost Ratio (GMVC)",                   "Economic returns",              1,
  "Benefit Cost Ratio (NRVC)",                   "Economic returns",              1,
  "Marginal Rate of Return",                     "Economic returns",              1,
  "Return to Labour",                            "Economic returns",              1,
  "Variable Cost",                               "Costs and labour",             -1,
  "Total Cost",                                  "Costs and labour",             -1,
  "Labour Cost",                                 "Costs and labour",             -1,
  "Labour Person Hours",                         "Costs and labour",             -1,
  "Carbon Dioxide Emissions",                    "Greenhouse gas emissions",     -1,
  "Nitrous Oxide Emissions",                     "Greenhouse gas emissions",     -1,
  "Methane Emissions",                           "Greenhouse gas emissions",     -1,
  "Emissions Intensity",                         "Greenhouse gas emissions",     -1
)
d <- d %>% select(-any_of(c("outcome_domain", "benefit"))) %>% left_join(outcome_lookup, by = "Out.SubInd")
gate(d %>% filter(is.na(outcome_domain)) %>% count(Out.SubInd), "outcomes missing from outcome_lookup")


# ==============================================================================
# P7. CONSTRAINT ATTRIBUTION (Module 4)
# ==============================================================================
# 7.1 Mechanism table: which constraint each practice can act on, and how.
# DECISION: "direct" = the practice acts on the constraint itself (lime on acidity,
# terraces on erosion); "indirect" = through another process (residue -> SOM ->
# water retention). Each link needs a citation before submission (column `source`).
constraint_links <- tribble(
  ~base_practice,       ~constraint,                         ~link,      ~mechanism,
  "pH",                 "Soil acidity",                      "direct",   "Neutralises exchangeable acidity and Al",
  "Biochar",            "Soil acidity",                      "indirect", "Liming effect of ash alkalinity",
  "Inputs Manure",      "Soil acidity",                      "indirect", "Base cations and organic anions can raise pH",
  "Terraces",           "Soil erosion and runoff",           "direct",   "Shortens slope length, slows runoff",
  "Bunds",              "Soil erosion and runoff",           "direct",   "Contour barrier slows runoff",
  "Bunds",              "Soil moisture deficit",             "direct",   "Retains runoff and increases infiltration",
  "Grass Strips",       "Soil erosion and runoff",           "direct",   "Vegetative barrier traps sediment",
  "Hedge",              "Soil erosion and runoff",           "direct",   "Vegetative barrier traps sediment",
  "Trench",             "Soil erosion and runoff",           "direct",   "Intercepts runoff",
  "Mulch",              "Soil erosion and runoff",           "direct",   "Surface cover protects against raindrop impact",
  "AgFor Prune Mulch",  "Soil erosion and runoff",           "direct",   "Surface cover",
  "AgFor Alley",        "Soil erosion and runoff",           "direct",   "Hedgerows act as contour barriers",
  "NoTill",             "Soil erosion and runoff",           "indirect", "Less disturbance; depends on residue cover",
  "MinTill",            "Soil erosion and runoff",           "indirect", "Less disturbance",
  "Tied Ridges",        "Soil erosion and runoff",           "indirect", "Retains runoff in furrows",
  "Ridge & Furrow",     "Soil erosion and runoff",           "indirect", "Retains runoff in furrows",
  "Intercrop",          "Soil erosion and runoff",           "indirect", "Longer and denser ground cover",
  "Grazing Controlled", "Soil erosion and runoff",           "indirect", "Maintains vegetative cover",
  "Mulch",              "Soil moisture deficit",             "direct",   "Reduces evaporation, improves infiltration",
  "Plastic Mulch",      "Soil moisture deficit",             "direct",   "Reduces evaporation",
  "AgFor Prune Mulch",  "Soil moisture deficit",             "direct",   "Reduces evaporation",
  "Tied Ridges",        "Soil moisture deficit",             "direct",   "In-situ rainwater harvesting",
  "Ridge & Furrow",     "Soil moisture deficit",             "direct",   "In-situ rainwater harvesting",
  "Zai Pits",           "Soil moisture deficit",             "direct",   "Concentrates water and organic inputs",
  "Planting Basins",    "Soil moisture deficit",             "direct",   "Concentrates water",
  "Trench",             "Soil moisture deficit",             "direct",   "Increases infiltration",
  "NoTill",             "Soil moisture deficit",             "indirect", "Improved infiltration and less evaporation with cover",
  "MinTill",            "Soil moisture deficit",             "indirect", "Improved infiltration",
  "Residue Unkn",       "Soil moisture deficit",             "indirect", "If retained on the surface",
  "Biochar",            "Soil moisture deficit",             "indirect", "Can raise water-holding capacity",
  "AgFor Alley",        "Soil moisture deficit",             "indirect", "Microclimate; may also compete for water",
  "Irrigation Supp",    "Water limitation (supply)",         "direct",   "Adds water; does not change the soil",
  "Irrigation Deficit", "Water limitation (supply)",         "direct",   "Adds water; does not change the soil",
  "Water Tanks",        "Water limitation (supply)",         "direct",   "Stores water for supplementary use",
  "Dam",                "Water limitation (supply)",         "direct",   "Stores water for supplementary use",
  "Inputs Manure",      "SOM depletion",                     "direct",   "Adds organic carbon",
  "Inputs Compost",     "SOM depletion",                     "direct",   "Adds organic carbon",
  "Green Manure",       "SOM depletion",                     "direct",   "Adds organic carbon",
  "Residue Incorp",     "SOM depletion",                     "direct",   "Adds organic carbon",
  "Residue Unkn",       "SOM depletion",                     "direct",   "Adds organic carbon",
  "AgFor Prune",        "SOM depletion",                     "direct",   "Adds organic carbon",
  "AgFor Prune Incorp", "SOM depletion",                     "direct",   "Adds organic carbon",
  "AgFor Prune Mulch",  "SOM depletion",                     "direct",   "Adds organic carbon",
  "AgFor Fallow",       "SOM depletion",                     "direct",   "Litter and root inputs during fallow",
  "Imp Fallow",         "SOM depletion",                     "direct",   "Litter and root inputs during fallow",
  "Biochar",            "SOM depletion",                     "direct",   "Adds stable carbon",
  "AgFor Alley",        "SOM depletion",                     "indirect", "Prunings returned to the soil",
  "Mulch",              "SOM depletion",                     "indirect", "Gradual decomposition of cover",
  "NoTill",             "SOM depletion",                     "indirect", "Slower decomposition",
  "Rotation",           "SOM depletion",                     "indirect", "Depends on the crops in the rotation",
  "MinTill",            "Soil compaction and structure",     "direct",   "Changes soil disturbance and structure",
  "NoTill",             "Soil compaction and structure",     "direct",   "Changes soil disturbance and structure",
  "Grazing Controlled", "Soil compaction and structure",     "direct",   "Reduces trampling",
  "Biochar",            "Soil compaction and structure",     "indirect", "Lowers bulk density",
  "Inputs Manure",      "Soil compaction and structure",     "indirect", "Improves aggregation",
  "Inputs Compost",     "Soil compaction and structure",     "indirect", "Improves aggregation",
  "Rotation",           "Biological constraints (pests, weeds)", "direct", "Breaks pest and disease cycles",
  "Intercrop",          "Biological constraints (pests, weeds)", "direct", "Suppresses weeds and some pests"
) %>% mutate(source = "TO CITE")
gate(long %>% distinct(base_practice) %>% anti_join(constraint_links, by = "base_practice"),
     "practices with no constraint link (check whether intended)")
save_csv(constraint_links, "constraint_links_mechanisms.csv")

# 7.2 Site-level indicators: measured in the study (tier 1) or spatially derived (tier 2)
to_pct <- function(x, unit) case_when(unit == "%" ~ x, unit %in% c("g/kg", "mg/g") ~ x / 10, TRUE ~ NA_real_)
sites <- d %>%
  group_by(.data[[STUDY_ID]], Site.ID) %>%
  summarise(lon = first(Longitude), lat = first(Latitude), AEZ16simple = first(AEZ16simple),
            ph_measured = mean(Soil.pH[!str_detect(coalesce(Soil.pH.Method, ""), "KCl|CaCl")], na.rm = TRUE),
            soc_measured_pct = mean(to_pct(SOC, SOC.Unit), na.rm = TRUE),
            texture_measured = first(na.omit(Soil.Texture)),
            map_reported = mean(MAP, na.rm = TRUE),
            sand_spatial = mean(SND, na.rm = TRUE),             # ERA site covariate (spatially derived)
            rain_spatial = mean(Mean.Annual.Precip, na.rm = TRUE), # ERA site covariate (spatially derived)
            .groups = "drop") %>%
  mutate(across(where(is.numeric), ~ if_else(is.nan(.x), NA_real_, .x)))

# Optional tier 2 from the constraint rasters written by 01_constraint_maps.R
if (dir.exists(CONSTRAINT_RASTER_DIR) && requireNamespace("terra", quietly = TRUE)) {
  pts <- terra::vect(as.data.frame(sites[!is.na(sites$lon), c("lon", "lat")]), geom = c("lon", "lat"), crs = "EPSG:4326")
  for (k in c("ph", "som", "bd", "sand", "slope")) {
    f <- file.path(CONSTRAINT_RASTER_DIR, paste0(k, ".tif"))
    if (file.exists(f)) sites[[paste0(k, "_raster")]][!is.na(sites$lon)] <- terra::extract(terra::rast(f), pts)[[2]]
  }
}
for (k in c("ph_raster", "som_raster", "bd_raster", "slope_raster")) if (!k %in% names(sites)) sites[[k]] <- NA_real_

# 7.3 Constraint status per site, with the evidence tier used
status <- function(measured, modelled, test) case_when(
  !is.na(measured) & test(measured) ~ "present (study-reported)",
  !is.na(measured)                  ~ "absent (study-reported)",
  !is.na(modelled) & test(modelled) ~ "probable (spatial estimate)",
  !is.na(modelled)                  ~ "unlikely (spatial estimate)",
  TRUE                              ~ "unknown")
sites <- sites %>% mutate(
  `Soil acidity`                  = status(ph_measured, ph_raster, function(x) x < THR$ph),
  `SOM depletion`                 = status(soc_measured_pct, som_raster / 1.724, function(x) x < THR$soc_pct),
  `Soil moisture deficit`         = status(map_reported, rain_spatial, function(x) x < THR$map_mm),
  `Water limitation (supply)`     = `Soil moisture deficit`,
  `Soil compaction and structure` = status(NA_real_, bd_raster, function(x) x > THR$bd),
  `Soil erosion and runoff`       = status(NA_real_, slope_raster, function(x) x > THR$slope),
  `Biological constraints (pests, weeds)` = "unknown",
  low_whc_sand = case_when(!is.na(sand_spatial) & sand_spatial > THR$sand ~ TRUE,
                           !is.na(sand_spatial) ~ FALSE))
save_csv(sites, "site_constraint_indicators.csv")
qa_site_status <- sites %>%
  pivot_longer(c(`Soil acidity`, `SOM depletion`, `Soil moisture deficit`, `Soil compaction and structure`,
                 `Soil erosion and runoff`), names_to = "constraint", values_to = "status") %>%
  count(constraint, status, name = "sites")
print(qa_site_status); save_csv(qa_site_status, "qa_site_constraint_status.csv")


# ==============================================================================
# P8. EFFECT SIZES AND SAMPLING VARIANCES (Module 2)
# ==============================================================================
# Effect size  : lnRR = ln(MeanT / MeanC) (identical to ERA's yi, checked in P2)
# Variance     : Nakagawa et al. (2023) — pooled CV^2 from SD-reporting
#                observations, applied to every observation:
#                v = CVt^2/nT + CVc^2/nC + CVt^4/(2nT^2) + CVc^4/(2nC^2)
# Bias-correct : lnRR_bc = lnRR + 0.5 (CVt^2/nT - CVc^2/nC)
# Direction    : lnRR_benefit = benefit * lnRR (positive = improvement)
# DECISION: Rep is used as n for both arms (ERA records one replication value).
es <- d %>% filter(rr_computable) %>% mutate(
  lnRR  = log(MeanT / MeanC),
  cv_T  = if_else(!is.na(sd_T) & sd_T >= 0, sd_T / MeanT, NA_real_),
  cv_C  = if_else(!is.na(sd_C) & sd_C >= 0, sd_C / MeanC, NA_real_),
  cv_ok = !is.na(cv_T) & !is.na(cv_C) & cv_T <= CV_MAX & cv_C <= CV_MAX)

# Pooled CVs on observations, within outcome x crop where possible, else outcome
pool <- function(df) df %>% summarise(n_sd = n(), pcv_T = sum(Rep * cv_T) / sum(Rep),
                                       pcv_C = sum(Rep * cv_C) / sum(Rep), .groups = "drop")
cv_prod <- es %>% filter(cv_ok, Rep >= 1) %>% group_by(Out.SubInd, Product.Simple) %>% pool() %>% filter(n_sd >= MIN_SD_OBS)
cv_out  <- es %>% filter(cv_ok, Rep >= 1) %>% group_by(Out.SubInd) %>% pool() %>% filter(n_sd >= MIN_SD_OBS)
cv_all  <- es %>% filter(cv_ok, Rep >= 1) %>% pool()          # last resort: all outcomes

es <- es %>%
  left_join(cv_prod %>% select(Out.SubInd, Product.Simple, pT1 = pcv_T, pC1 = pcv_C), by = c("Out.SubInd", "Product.Simple")) %>%
  left_join(cv_out  %>% select(Out.SubInd, pT2 = pcv_T, pC2 = pcv_C), by = "Out.SubInd") %>%
  mutate(cv_source = case_when(!is.na(pT1) ~ "outcome x crop", !is.na(pT2) ~ "outcome", TRUE ~ "all outcomes"),
         pcv_T = coalesce(pT1, pT2, cv_all$pcv_T), pcv_C = coalesce(pC1, pC2, cv_all$pcv_C),
         n = Rep,
         vi = pcv_T^2 / n + pcv_C^2 / n + pcv_T^4 / (2 * n^2) + pcv_C^4 / (2 * n^2),
         lnRR_bc = lnRR + 0.5 * (pcv_T^2 / n - pcv_C^2 / n),
         # observed-SD variance (reference / sensitivity), Lajeunesse (2011)
         vi_observed = if_else(cv_ok, cv_T^2 / n + cv_C^2 / n + cv_T^4 / (2 * n^2) + cv_C^4 / (2 * n^2), NA_real_),
         # covariance with other comparisons sharing this control = CVc^2/nC
         cov_shared = pcv_C^2 / n,
         lnRR_benefit = benefit * lnRR_bc,
         pct_change = 100 * (exp(lnRR_bc) - 1)) %>%
  select(-pT1, -pC1, -pT2, -pC2)
save_csv(bind_rows(cv_prod %>% mutate(level = "outcome x crop"), cv_out %>% mutate(level = "outcome"),
                   cv_all %>% mutate(level = "all")), "pooled_cv.csv")

# CHECK: variance diagnostics
qa_variance <- es %>% group_by(outcome_domain) %>% summarise(
  obs = n(), pct_with_observed_sd = round(100 * mean(cv_ok)), pct_single_rep = round(100 * mean(Rep < 2)),
  median_vi = median(vi), pct_cv_from_outcome_crop = round(100 * mean(cv_source == "outcome x crop")),
  pct_sharing_control = round(100 * mean(n_sharing_control > 1)), .groups = "drop") %>% arrange(desc(obs))
print(qa_variance); save_csv(qa_variance, "qa_variance_by_domain.csv")

# Helper for later models: block variance-covariance matrix for shared controls
make_V <- function(df) {
  V <- diag(df$vi)
  idx <- split(seq_len(nrow(df)), df$control_group)
  for (g in idx[lengths(idx) > 1]) for (i in g) for (j in g) if (i != j) V[i, j] <- df$cov_shared[i]
  V
}


# ==============================================================================
# P9. ANALYTIC TABLES AND TRACEABILITY
# ==============================================================================
analytic_long <- es %>%
  inner_join(long, by = c("Index", "SubPrName"), relationship = "many-to-many") %>%
  left_join(constraint_links %>% select(base_practice, constraint, link), by = "base_practice",
            relationship = "many-to-many") %>%
  left_join(sites %>% select(all_of(STUDY_ID), Site.ID, `Soil acidity`:`Biological constraints (pests, weeds)`) %>%
              pivot_longer(-c(all_of(STUDY_ID), Site.ID), names_to = "constraint", values_to = "site_status"),
            by = c(STUDY_ID, "Site.ID", "constraint"))

exclusion_log <- bind_rows(excl)
save_csv(exclusion_log %>% count(reason, name = "rows") %>%
           left_join(exclusion_log %>% group_by(reason) %>% summarise(studies = n_distinct(Code)), by = "reason"),
         "exclusion_summary.csv")
save_csv(exclusion_log, "exclusion_log.csv")
saveRDS(es, out("analytic_obs.rds")); save_csv(es, "analytic_obs.csv")
saveRDS(analytic_long, out("analytic_long.rds"))
saveRDS(list(make_V = make_V, thresholds = THR, err_unknown_as = ERR_UNKNOWN_AS), out("prep_settings.rds"))

message(sprintf("Analytic dataset: %d comparisons, %d studies (%d not computable kept for coverage only)",
                nrow(es), n_distinct(es[[STUDY_ID]]), sum(!d$rr_computable)))
writeLines(capture.output(sessionInfo()), out("sessionInfo_prep.txt"))
