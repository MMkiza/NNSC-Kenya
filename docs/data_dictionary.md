# Data dictionary: `outputs/prep/analytic_obs.csv`

`analytic_obs.csv` has one row per treatment–control comparison. A comparison is a paired treatment and control from the same experiment, site, season, crop and outcome.

Columns inherited from ERA keep their ERA names and definitions; see the ERA documentation. The table below describes the main columns from ERA and the columns added by this workflow.

## Identifiers and context (from ERA)

| Column | Description |
|---|---|
| `Code` | Study identifier |
| `Index` | Comparison (row) identifier |
| `Site.ID`, `Latitude`, `Longitude` | Study site and its coordinates |
| `CID`, `TID` | Identifiers of the control and the treatment |
| `C.Descrip`, `T.Descrip` | Free-text descriptions of the control and the treatment |
| `SubPrName` | Practices in the treatment only (the contrast tested) |
| `SubPrName.Base` | Practices applied to both the treatment and the control |
| `Product.Simple` | Crop |
| `Out.SubInd` | Outcome indicator |
| `MeanC`, `MeanT` | Control and treatment means |
| `Rep` | Number of replicates |
| `AEZ16simple` | Agroecological zone (temperature / moisture regime) |

## Classification (added by `02_prepare_evidence.R`)

| Column | Description |
|---|---|
| `contrast_type` | `A`: practice alone, no fertiliser in either the treatment or the control. `B`: practice added to fertiliser, with the same fertiliser in both. `C`: practice combined with fertiliser that the control did not receive |
| `practice_type` | Single non-nutrient practice or combination of practices |
| `background_practice` | Another non-nutrient practice applied to both the treatment and the control |
| `outcome_domain` | One of 11 outcome domains (crop productivity, soil water, erosion and runoff, SOM, etc.) |
| `benefit` | `+1` if an increase is desirable, `-1` if a decrease is desirable (e.g. erosion, costs) |
| `text_flag`, `ctrl_aggregated` | Disagreement between ERA codes and the free-text descriptions (QA) |
| `control_group` | Comparisons sharing the same control (used for correlated errors) |

Practice-level classification (`base_practice`, `standardized_intervention`, `intervention_family`) and practice → constraint links (`constraint`, `link` = direct or indirect) are in `analytic_long` (re-created by script 02) and `constraint_links_mechanisms.csv`.

## Effect sizes (added by `02_prepare_evidence.R`)

| Column | Description |
|---|---|
| `lnRR` | ln(MeanT / MeanC) |
| `lnRR_bc` | Bias-corrected lnRR |
| `vi` | Sampling variance, from pooled coefficients of variation |
| `vi_observed` | Sampling variance from reported SDs, where available |
| `cv_source` | Level at which the coefficient of variation was pooled |
| `lnRR_benefit` | `benefit × lnRR_bc` (positive = improvement) |
| `pct_change` | 100 × (exp(lnRR_bc) − 1) |
| `err_type`, `sd_T`, `sd_C` | Reported error type and the standard deviations derived from it |
