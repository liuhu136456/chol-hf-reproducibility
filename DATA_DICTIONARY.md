# Data dictionary

## Patient scores

| File | Unit | Key fields |
|---|---|---|
| `ssgsea_HS_FS_three_cohorts.csv` | Patient/tumor | `sample`, `cohort`, `hypoxia_score`, `ferroptosis_score` |
| `HF_scores_ICGC.csv` | Patient/tumor | HS, FS, within-cohort z-scores, additive HF score, clinical fields |
| `HF_scores_EMTAB.csv` | Patient/tumor | HS, FS, within-cohort z-scores, additive HF score, OS and vascular invasion |
| `HF_scores_TCGA.csv` | Patient/tumor | HS, FS, within-cohort z-scores, additive HF score, age and stage |
| `joint_high_sample_assignments.csv` | Patient/tumor | Median-defined HS/FS groups and four-level joint group |
| `cohort_survival_tissue_data.csv` | Patient/tumor | Survival, HF, ESTIMATE, MCP-counter and clinical covariates used in adjusted models |
| `immune_scores_all_cohorts.csv` | Patient/tumor | ESTIMATE, MCP-counter, TIDE, CAF/TME and checkpoint transcript summaries |

## Score definitions

- HS: ssGSEA score for MSigDB HALLMARK_HYPOXIA (200 genes).
- FS: ssGSEA score for the final 142-gene mixed ferroptosis-related set.
- z(HS), z(FS): within-cohort standardization.
- Additive HF: `z(HS) + z(FS)`.
- Joint-high: HS and FS both at or above their within-cohort medians.
- Joint-low: HS and FS both below their within-cohort medians.

## Model outputs

The model-output tables preserve column names used by the analysis scripts.
Effect estimates are on the log-hazard scale unless `hr` is explicitly given.
Confidence intervals are 95%. `NA` denotes a non-estimable stratum or model.
