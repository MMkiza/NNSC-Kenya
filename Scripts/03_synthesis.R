# ==============================================================================
# 03_synthesis.R  —  Module 6: quantitative synthesis
# Kenya evidence synthesis on non-nutrient soil constraints
#
# Input : outputs/prep/analytic_obs.rds and analytic_long.rds (02_prepare_evidence.R)
# Output: outputs/synthesis/  tables (csv) and figures (png)
#
# WHAT IS ESTIMATED
#   Two separate questions (never pooled), for single-practice treatments:
#     A  effect of the practice alone (no fertiliser in either arm)
#     B  added effect of the practice in a fertilised system
#   Type C (practice + fertiliser) is summarised descriptively in a separate table.
#
# MODEL (per family x outcome x contrast type, when >= MIN_STUDIES studies)
#   lnRR_ij = b0 + u_j + e_ij + sampling error,  u_j ~ study, e_ij ~ effect size
#   - Sampling variances from the pooled-CV method (02_prepare_evidence.R)
#   - Comparisons sharing a control get correlated sampling errors (cov = CVc^2/n)
#   - Inference uses cluster-robust (CR2) standard errors with small-sample
#     corrections, clustered by study (Pustejovsky & Tipton 2022), so results do
#     not depend on the variance-covariance matrix being exactly right
#   Each estimate is reported next to the descriptive median and sign
#   consistency, so readers see both precision-weighted and unweighted summaries.
#
# ANALYSES
#   6.1 Practice-family effects on crop yield, A and B side by side
#   6.2 Effects on the constraint itself (SOC, soil water, erosion and runoff)
#   6.3 Effects by constraint status at the study site (the "constraint link")
#   6.4 Effects by agroecological zone (where data allow)
#   6.5 Sensitivity analyses
#   6.6 Small-study / publication-bias check
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(stringr); library(purrr); library(tibble)
  library(metafor); library(clubSandwich); library(ggplot2); library(forcats)
})

# ---- Settings ----------------------------------------------------------------
PROJECT_DIR <- "."
OUT_DIR     <- file.path(PROJECT_DIR, "outputs")
PREP_DIR    <- file.path(OUT_DIR, "prep")
SYN_DIR     <- file.path(OUT_DIR, "synthesis")
dir.create(SYN_DIR, showWarnings = FALSE, recursive = TRUE)
STUDY_ID    <- "Code"
SCRIPT_DIR  <- file.path(PROJECT_DIR, "scripts")   # folder holding 00_functions.R
MIN_STUDIES <- 5          # minimum studies for a model estimate
MIN_ES      <- 10         # minimum effect sizes for a model estimate
set.seed(2026)

out <- function(f) file.path(SYN_DIR, f)
save_csv <- function(x, f) write.csv(x, out(f), row.names = FALSE, fileEncoding = "UTF-8")
save_plot <- function(p, f, w, h) ggsave(out(f), p, width = w, height = h, dpi = 400, bg = "white")

es   <- readRDS(file.path(PREP_DIR, "analytic_obs.rds"))
long <- readRDS(file.path(PREP_DIR, "analytic_long.rds"))
es$study <- es[[STUDY_ID]]; long$study <- long[[STUDY_ID]]

# Shared model functions (make_V, fit_ml, by_group, status_test)
source(file.path(SCRIPT_DIR, "00_functions.R"))
solo_AB <- long %>% filter(practice_type == "Solo", str_detect(contrast_type, "^[AB]"))
ctype_short <- function(x) if_else(str_detect(x, "^A"), "A: practice alone", "B: added to fertiliser")


# ==============================================================================
# 6.1 Practice-family effects on crop yield (A and B side by side)
# ==============================================================================
cy <- solo_AB %>% filter(Out.SubInd == "Crop Yield") %>% distinct(Index, .keep_all = TRUE)
res_cy <- by_group(cy, c("contrast_type", "intervention_family")) %>% mutate(contrast = ctype_short(contrast_type))
save_csv(res_cy, "6_1_crop_yield_by_family_and_contrast.csv")
print(res_cy %>% select(contrast, intervention_family, studies, k, pct, pct_lb, pct_ub, p, I2, note), n = 40)

# Practice level (standardized interventions), same structure
res_cy_practice <- by_group(cy, c("contrast_type", "intervention_family", "standardized_intervention")) %>%
  mutate(contrast = ctype_short(contrast_type))
save_csv(res_cy_practice, "6_1b_crop_yield_by_practice_and_contrast.csv")

# Type C (package effects): descriptive only
pkg <- long %>% filter(practice_type == "Solo", str_detect(contrast_type, "^C"), Out.SubInd == "Crop Yield") %>%
  distinct(Index, .keep_all = TRUE) %>% group_by(intervention_family) %>%
  summarise(studies = n_distinct(study), k = n(), median_pct = 100 * (exp(median(lnRR_bc)) - 1), .groups = "drop")
save_csv(pkg, "6_1c_crop_yield_package_effects_typeC.csv")


# ==============================================================================
# 6.2 Effects on the constraint itself (does the practice change the soil?)
# ==============================================================================
# Practice families are analysed on the outcome that measures the constraint they
# DIRECTLY address. Erosion/runoff use lnRR_benefit (positive = less erosion).
constraint_outcome <- tribble(
  ~constraint,                 ~outcome_domain,
  "SOM depletion",             "Soil organic matter",
  "Soil moisture deficit",     "Soil water",
  "Soil erosion and runoff",   "Erosion and runoff")
co <- solo_AB %>% filter(link == "direct") %>% inner_join(constraint_outcome, by = c("constraint", "outcome_domain")) %>%
  distinct(Index, constraint, intervention_family, .keep_all = TRUE)
res_co <- by_group(co, c("constraint", "outcome_domain", "intervention_family"), y = "lnRR_benefit")
save_csv(res_co, "6_2_effects_on_constraint_outcomes.csv")
print(res_co %>% select(constraint, intervention_family, studies, k, pct, pct_lb, pct_ub, p, note), n = 40)


# ==============================================================================
# 6.3 Constraint link: crop-yield effect by constraint status at the study site
# ==============================================================================
# For practices that DIRECTLY address a constraint: is the yield effect different
# where the constraint is present (study-reported) than where it is absent?
# Only study-reported status is used for the test; spatial estimates are a
# sensitivity once 01_constraint_maps.R has written the rasters.
cl <- solo_AB %>% filter(Out.SubInd == "Crop Yield", link == "direct",
                         str_detect(site_status, "study-reported")) %>%
  mutate(status = if_else(str_detect(site_status, "^present"), "present", "absent")) %>%
  distinct(Index, constraint, .keep_all = TRUE)
res_cl <- by_group(cl, c("constraint", "status"))          # subgroup estimates (A and B together)
mod_test <- cl %>% group_by(constraint) %>% group_modify(~ status_test(.x)) %>% ungroup()
save_csv(res_cl, "6_3_crop_yield_by_constraint_status.csv"); save_csv(mod_test, "6_3b_constraint_status_moderator_test.csv")
print(res_cl %>% select(constraint, status, studies, k, pct, pct_lb, pct_ub)); print(mod_test)


# ==============================================================================
# 6.4 Agroecological zones (AEZ16simple; cool humid / cool sub-humid / warm)
# ==============================================================================
res_aez <- by_group(cy %>% filter(!is.na(AEZ16simple), !str_detect(AEZ16simple, ",")),
                    c("contrast_type", "intervention_family", "AEZ16simple")) %>%
  mutate(contrast = ctype_short(contrast_type))
save_csv(res_aez, "6_4_crop_yield_by_aez.csv")


# ==============================================================================
# 6.5 Sensitivity analyses (crop yield, family level)
# ==============================================================================
sens <- list(
  main               = list(df = cy),
  observed_SD_only   = list(df = cy %>% filter(!is.na(vi_observed)) %>% mutate(vi = vi_observed)),
  no_single_rep      = list(df = cy %>% filter(Rep >= 2)),
  no_text_flags      = list(df = cy %>% filter(is.na(text_flag))),
  no_shared_bg_practice = list(df = cy %>% filter(!background_practice)),
  independent_errors = list(df = cy, V_fun = function(d) diag(d$vi, nrow(d))),
  unweighted         = list(df = cy %>% mutate(vi = 1e-8, cov_shared = 0)))
res_sens <- imap_dfr(sens, function(s, nm) {
  vf <- if (is.null(s$V_fun)) make_V else s$V_fun
  s$df %>% group_by(contrast_type, intervention_family) %>%
    group_modify(~ fit_ml(.x, V_fun = vf)) %>% ungroup() %>% mutate(analysis = nm)
}) %>% mutate(contrast = ctype_short(contrast_type))
save_csv(res_sens, "6_5_sensitivity_crop_yield.csv")
sens_wide <- res_sens %>% select(analysis, contrast, intervention_family, pct) %>%
  pivot_wider(names_from = analysis, values_from = pct)
save_csv(sens_wide, "6_5b_sensitivity_summary_wide.csv")
print(sens_wide, n = 40)


# ==============================================================================
# 6.6 Small-study effects (multilevel Egger-type test, crop yield)
# ==============================================================================
egger <- cy %>% group_by(contrast_type) %>% group_modify(~ {
  d <- .x %>% filter(is.finite(lnRR_bc), vi > 0); d$es_id <- seq_len(nrow(d)); d$sei <- sqrt(d$vi)
  m <- rma.mv(lnRR_bc, make_V(d), mods = ~ sei, random = list(~ 1 | study, ~ 1 | es_id), data = d, sparse = TRUE)
  t <- coef_test(m, vcov = "CR2", cluster = d$study)
  tibble(k = nrow(d), studies = n_distinct(d$study), slope_se = m$b[2], p_robust = t$p_Satt[2])
}) %>% ungroup()
save_csv(egger, "6_6_small_study_test.csv"); print(egger)


# ==============================================================================
# FIGURES
# ==============================================================================
# Fig: crop-yield effects by family, A vs B (estimates with >= MIN_STUDIES only)
fp <- res_cy %>% filter(is.na(note) | str_detect(note, "caution")) %>%
  mutate(sig = if_else(p < 0.05, "P < 0.05", "P >= 0.05"),
         lab = paste0(studies, " / ", k))
if (nrow(fp)) {
  g <- ggplot(fp, aes(pct, fct_reorder(intervention_family, pct, .fun = max), colour = contrast, group = contrast)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55") +
    geom_errorbar(aes(xmin = pct_lb, xmax = pct_ub), width = 0.25, orientation = "y",
                  position = position_dodge(width = 0.6)) +
    geom_point(aes(shape = sig), size = 2.6, position = position_dodge(width = 0.6), fill = "white") +
    geom_text(aes(x = pct_ub, label = lab), hjust = -0.15, size = 2.8, show.legend = FALSE,
              position = position_dodge(width = 0.6)) +
    scale_shape_manual(values = c("P < 0.05" = 16, "P >= 0.05" = 21), name = NULL) +
    scale_colour_manual(values = c("A: practice alone" = "#B5651D", "B: added to fertiliser" = "#2F6B3A"), name = NULL) +
    scale_x_continuous(labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0.05, 0.25))) +
    labs(x = "Change in crop yield (%, 95% CI, cluster-robust)", y = NULL,
         caption = "Labels: studies / effect sizes. Three-level models; single-practice treatments.") +
    theme_classic(base_size = 11) + theme(legend.position = "bottom")
  save_plot(g, "Fig_crop_yield_by_family_A_vs_B.png", 8.5, 6)
}

# Fig: effects on the constraint outcomes
fc <- res_co %>% filter(is.na(note) | str_detect(note, "caution"))
if (nrow(fc)) {
  g2 <- ggplot(fc, aes(pct, fct_reorder(intervention_family, pct))) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55") +
    geom_errorbar(aes(xmin = pct_lb, xmax = pct_ub), width = 0.2, orientation = "y") +
    geom_point(size = 2.4, colour = "#2F6B3A") +
    geom_text(aes(x = pct_ub, label = paste0(studies, " / ", k)), hjust = -0.15, size = 2.8) +
    facet_wrap(~ outcome_domain, scales = "free", ncol = 1) +
    scale_x_continuous(labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0.05, 0.3))) +
    labs(x = "Improvement in the constraint indicator (%, 95% CI)", y = NULL,
         caption = "Erosion and runoff: positive = less erosion or runoff. Labels: studies / effect sizes.") +
    theme_classic(base_size = 11) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
  save_plot(g2, "Fig_effects_on_constraint_outcomes.png", 7.5, 7)
}
writeLines(capture.output(sessionInfo()), out("sessionInfo_synthesis.txt"))
message("Done: ", normalizePath(SYN_DIR))
