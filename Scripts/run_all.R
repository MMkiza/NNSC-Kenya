# Runs the full NNSC workflow from the repository root.
# Usage (from the repository root):  source("run_all.R")
# Each script can also be run on its own, in this order.

steps <- c(
  "scripts/01_constraint_maps.R",     # spatial indicators (downloads layers on first run)
  "scripts/02_prepare_evidence.R",    # screening, classification, effect sizes
  "scripts/03_synthesis.R",           # meta-analysis
  "scripts/04_evidence_gaps.R",       # evidence levels and gap tables
  "scripts/figures/fig_conceptual_framework.R",
  "scripts/figures/fig_screening_flow.R",
  "scripts/figures/fig_evidence_matrix_constraint.R",
  "scripts/figures/fig_evidence_matrix_aez.R",
  "scripts/figures/fig_cropland_small.R"
)

for (s in steps) {
  message("\n==== Running ", s, " ====")
  source(s, local = new.env())
}
message("\nDone. Results are in outputs/.")
