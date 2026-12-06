# IMBIO-D-26-01834 reproducibility materials

This repository contains the curated R analysis code and selected derived data
accompanying:

**Jointly high hypoxia- and ferroptosis-related transcription is associated
with a stroma-rich, immune-regulatory microenvironment and poor prognosis in
cholangiocarcinoma: a multi-cohort and single-cell integrative analysis**

## Start here

- `code/R_by_step/README.md`: curated R code organized by nine manuscript
  analysis stages.
- `code/R_by_step/R_CODE_INDEX.csv`: script-to-input/output/manuscript mapping.
- `derived_data/gene_sets/`: final and source gene sets plus the E1 audit.
- `derived_data/sample_mappings/`: cohort identifiers, clinical mappings and
  Supplementary Table S8.
- `derived_data/patient_scores/`: HS, FS, HF, joint-high and immune scores.
- `derived_data/model_outputs/`: survival, incremental-value, stromal,
  single-cell, WGCNA and other model outputs.

## Scope

This is an associative reanalysis of public transcriptomic, single-cell and
cell-line pharmacogenomic data. It does not establish causality, biological
synergy, ferroptotic cell death or patient treatment response.

Raw third-party expression matrices are not redistributed. Their official
accessions are listed in `SOURCE_DATA.md`. This upload is limited to R analysis
code and selected derived tabular material; non-R preprocessing scripts,
manuscript table copies, publication figures and source-audit snapshots are
outside its scope.

## Execution

Review `RUN_ORDER.md` and `ENVIRONMENT.md` before running the code. The
curated scripts in `code/R_by_step/` are the starting point. Some original
scripts retain analysis-time Windows paths and may depend on upstream files
that are not redistributed here; `R_CODE_INDEX.csv` records the intended
inputs and outputs.

## Integrity

- `RELEASE_AUDIT.json` records release counts and automated checks.
