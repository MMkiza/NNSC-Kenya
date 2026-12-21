# NNSC-Kenya: Evidence dataset on solutions for non-nutrient soil constraints

**The NNSC-Kenya** has two parts:

- A dataset of field-experiment evidence on soil management practices that address **non-nutrient soil constraints** in Kenya.
- The R workflow that builds and analyses the dataset. The workflow can be rerun for any other African country covered by the source database.

**Explore the results online:** [mmkiza.github.io/NNSC-Kenya](https://mmkiza.github.io/NNSC-Kenya/). The page reads the tables in `outputs/`, so it updates whenever the workflow is rerun and the results are pushed.

Non-nutrient soil constraints are physical, chemical and biological limitations that restrict crop performance even when nutrients are supplied. They include:

- soil acidity;
- depletion of soil organic matter (SOM);
- soil moisture deficit and limited water supply;
- erosion and runoff;
- compaction and structural degradation;
- biological constraints (pests and weeds);
- salinity and sodicity;
- waterlogging.

The evidence comes from treatment–control comparisons in field experiments compiled in the **Evidence for Resilient Agriculture (ERA)** database.

## What the workflow produces

1. **Constraint indicator maps.** Soil pH, SOM, bulk density, sand content, slope and annual rainfall on cropland. These are used to describe the soil and climate conditions at each study site.
2. **A screened evidence dataset.** ERA comparisons screened to soil management practices. Each comparison is classified by:
   - practice and intervention family;
   - the constraint(s) the practice addresses, as a direct or indirect link;
   - outcome domain;
   - contrast type: the practice alone, the practice added to fertilizer, or the practice combined with fertilizer;
   - constraint status at the study site.
3. **Effect sizes and syntheses.** Log response ratios pooled with three-level random-effects models and cluster-robust inference. Effects are estimated for crop yield and for constraint indicators, by intervention family, contrast type, agroecological zone and site constraint status.
4. **An evidence gap assessment.** Each constraint is graded by evidence level, and gaps are mapped by intervention family × outcome, crop and agroecological zone.
5. **Evidence maps.** Matrices of studies and comparisons by intervention family × constraint and by intervention family × agroecological zone.

## Repository structure

```
.
├── README.md                 this file
├── index.html                results explorer, served by GitHub Pages
├── .nojekyll                 tells GitHub Pages to serve files as they are
├── LICENSE                   licence for the code
├── CITATION.cff              how to cite (read by GitHub)
├── .zenodo.json              metadata for the Zenodo archive and DOI
├── run_all.R                 runs the full workflow
├── scripts/
│   ├── 00_functions.R        shared model functions (used by 03 and 04)
│   ├── 01_constraint_maps.R  cropland and constraint-indicator maps
│   ├── 02_prepare_evidence.R screening, classification, effect sizes
│   ├── 03_synthesis.R        meta-analysis
│   ├── 04_evidence_gaps.R    evidence levels and gap tables
│   └── figures/              stand-alone figure scripts
├── data/
│   └── era_ke.csv            ERA records for Kenya (input)
├── docs/
│   └── data_dictionary.md    description of the main dataset columns
└── outputs/
    ├── maps/                 written by 01 (not versioned; re-created on run)
    ├── prep/                 the evidence dataset, exclusion log, QA tables
    ├── synthesis/            pooled effects, sensitivity analyses
    ├── gaps/                 evidence levels and gap tables
    └── figures/              evidence maps and diagrams
```

## How to run

Open R in the repository root, then run:

```r
source("run_all.R")
```

Or run the scripts one at a time, in order (`scripts/01_…` to `scripts/04_…`, then the scripts in `scripts/figures/`).

- **First run:** script 01 downloads the spatial layers and caches them in `geodata_cache/`. This needs an internet connection.
- **Site classification:** script 02 uses the constraint layers from 01 to classify study sites. If the layers are missing, it uses only the soil and climate values reported by each study.

**R packages:** geodata, terra, sf, dplyr, tidyr, readr, stringr, metafor, clubSandwich, ggplot2, patchwork, forcats, scales, viridisLite.

## Main outputs

| File | Content |
|---|---|
| `outputs/prep/analytic_obs.csv` | **Main dataset.** Screened comparisons with their classification and effect sizes (see `docs/data_dictionary.md`) |
| `outputs/prep/exclusion_log.csv`, `exclusion_summary.csv` | Every excluded record and the reason it was excluded |
| `outputs/prep/constraint_links_mechanisms.csv` | Practice → constraint links (direct or indirect) and the mechanism |
| `outputs/prep/site_constraint_indicators.csv` | Constraint status of each study site, with its source |
| `outputs/synthesis/6_*.csv` | Pooled effects, moderator tests, sensitivity analyses |
| `outputs/gaps/7_*.csv` | Evidence levels and gap tables |
| `outputs/figures/` | Evidence matrices, screening flow, conceptual framework |

## Applying the workflow to another country

1. Put the ERA records for the country (or the full ERA compilation) in `data/`.
2. In `scripts/02_prepare_evidence.R`, set `ERA_INPUT` to that file and `COUNTRY` to the country name as written in ERA.
3. In `scripts/01_constraint_maps.R` and `scripts/figures/fig_cropland_small.R`, set `ISO3` to the country code (for example `"UGA"`, `"TZA"` or `"ETH"`).
4. In `scripts/figures/fig_screening_flow.R`, update `N0` and `S0`: the number of comparisons and studies extracted for the country.
5. Check the indicator thresholds in `THR` (script 01) and the practice and outcome lookup tables (script 02). Practices that ERA records for the new country but that are not yet in these tables are listed in `outputs/prep/qa_*.csv`.
6. Run `run_all.R`.

## Data sources

- **Evidence:** Evidence for Resilient Agriculture (ERA) database [https://doi.org/10.7910/DVN/C3YBNN], Version 2.
- **Soil properties:** SoilGrids 2.0.
- **Cropland:** GLAD global cropland (2019).
- **Climate:** WorldClim 2.1.
- **Elevation:** SRTM.
- **Boundaries:** GADM.

All spatial layers are accessed through the R package `geodata`. Users must follow the terms of use of each source.

## Licence

- **Code:** see `LICENSE`.
- **Derived data** in `outputs/`: [CC BY 4.0, to be confirmed]. ERA source data remain under the ERA licence.

## How to cite

Please cite the archived version using its DOI (see the badge above, or `CITATION.cff`)

## Contact

Mordecai Mkiza, Alliance of Bioversity International and CIAT. Email: m.mkiza@cgiar.org
