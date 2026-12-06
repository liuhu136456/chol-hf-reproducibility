# Analysis Outputs

Generated: 2026-11-23
Study type: observational multi-cohort survival and phenotype analysis

## Tables

- `joint_high_vs_HF_high_overlap.csv` - concordance of HF-high tertile and
  median-defined joint-high status.
- `joint_high_group_survival_counts.csv` - samples and early/late events in the
  joint-high and joint-low groups.
- `joint_high_vs_joint_low_microenvironment.csv` - microenvironment metrics in
  joint-high versus joint-low samples with within-cohort BH FDR.
- `piecewise_nested_model_lrt_by_cohort.csv` - nested HS versus HS+FS model tests.
- `piecewise_nested_model_lrt_fisher.csv` - Fisher-combined nested-model tests.
- `piecewise_score_and_joint_high_estimates.csv` - cohort-level piecewise model
  estimates.
- `piecewise_score_and_joint_high_pooled.csv` - fixed-effect pooled estimates.
- `cindex_apparent_by_cohort.csv` - apparent censoring-weighted C-indices.
- `cindex_optimism_corrected_by_cohort.csv` - 500-resample bootstrap optimism
  correction.
- `cindex_incremental_differences.csv` - paired bootstrap differences among
  clinical, HS, HF and HS+FS models.
- `E2_E3_Analysis_Results.xlsx` - consolidated multi-sheet evidence workbook.
- `Supplementary_Table_S4_Incremental_Value.xlsx` - reviewer-facing table with nested LRT, C-index, optimism correction and bootstrap differences.

## Scripts

- `e2_e3_joint_high_incremental.R` - complete reproducible analysis script.
- `../scripts/build_supp_table_s4_incremental_value.mjs` - Supplementary Table S4 workbook builder.

## Data

Inputs are read from the canonical analysis files; no raw source file is
overwritten. The analysis unit is one tumor sample from one patient.

## Main result

The joint-high phenotype retains the principal early survival and
stromal/myeloid associations, but the ferroptosis component does not
demonstrate reproducible incremental prognostic value beyond HS.
