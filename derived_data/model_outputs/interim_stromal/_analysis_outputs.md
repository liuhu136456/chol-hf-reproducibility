# Analysis Outputs

Generated: 2026-10-28
Study type: tissue-composition sensitivity analysis for a survival association

## Data

- `cohort_survival_tissue_data.csv` - merged HF, survival, ESTIMATE, and
  MCP-counter data for the three analytical cohorts.
- `HF_tissue_composition_correlations.csv` - correlations between HF and
  stromal, fibroblast, and monocytic-lineage scores.

## Tables

- `HF_adjusted_cox_by_cohort.csv` - cohort-specific Cox models fitted on
  common complete-case frames.
- `HF_adjusted_cox_meta_analysis.csv` - fixed-effect inverse-variance pooled
  estimates.
- `HF_adjustment_attenuation.csv` - change in the HF log hazard ratio after
  tissue-composition adjustment.
- `Supplementary_Table_S7.csv` - publication-format tissue-composition
  sensitivity table inserted into the manuscript.

## Analysis scripts

- `inspect_inputs.py` - input and identifier audit.
- `prepare_survival_data.py` - harmonizes cohort data and derived variables.
- `cox_tissue_sensitivity.R` - Cox models and meta-analysis.
- `make_supp_table_s7.py` - creates the publication-format Supplementary
  Table S7 CSV from the model outputs.
- `update_manuscript.py` - inserts the verified results and Supplementary
  Table S7 into the manuscript.
- `verify_docx_update.py` - checks the revised manuscript text, table contents,
  and file integrity.

## Important data-quality note

The existing `TumorPurity` field is effectively constant (`0.8221-0.8225`)
because the published ESTIMATE purity calibration was applied to rank-equivalent
GSVA scores rather than the original ESTIMATE score scale. It was excluded from
modelling and removed from the supplementary results table. ESTIMATE stromal
score and MCP-counter fibroblast score were used instead.
