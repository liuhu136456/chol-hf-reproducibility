# Analysis Outputs

Generated: 2026-10-28
Study type: time-varying survival sensitivity analysis

## Estimands

- Primary: per-1-SD HF hazard ratio in clinical-adjusted piecewise Cox models
  for 0-24 months and >24 months, with separate baseline hazards.
- Secondary: unadjusted restricted mean survival time difference at 24 months
  between HF-high and HF-low tertiles.
- The constant per-SD HR is retained only as a descriptive summary because the
  proportional hazards assumption was not satisfied.

## Tables

- `piecewise_HF_HR_by_cohort.csv` - cohort-specific adjusted and unadjusted
  period estimates.
- `piecewise_HF_HR_meta_analysis.csv` - fixed-effect inverse-variance pooled
  estimates for each period.
- `piecewise_HF_HR_validation_meta_analysis.csv` - validation-only
  (E-MTAB-6389 plus TCGA-CHOL) fixed-effect estimates for each period.

## Scripts

- `time_stratified_adjusted.R` - fits and pools the piecewise models.
- `update_manuscript.py` - updates the abstract, methods, results, discussion,
  conclusion, Figure 5 caption, and Table 5.
- `verify_docx_update.py` - checks the revised table, wording, and DOCX package.
- `apply_validation_interpretation_fix.py` - distinguishes constant-HR from
  time-varying validation and updates the manuscript.
- `verify_validation_interpretation_fix.py` - checks the manuscript table,
  rendered text, page boundaries and abstract word limit.

## Covariate status

- Piecewise HRs are adjusted for the same cohort-specific clinical covariates
  as the original main models.
- RMST differences are unadjusted. Treatment and performance-status data were
  unavailable for some cohorts and were not included.

## Interpretation

- The descriptive constant-HR model was not significant in either validation
  cohort or in the validation-only pooled analysis.
- The primary clinical-adjusted 0-24-month piecewise association was
  significant in E-MTAB-6389 but not TCGA-CHOL. Validation-only pooling gave a
  fixed-effect HR of 1.81 (95% CI 1.29-2.53; P<0.001).
- After 24 months, the validation-only pooled HR was 0.93 (95% CI 0.63-1.35;
  P=0.690). External support is therefore partial, and the full model,
  thresholds and time horizon remain externally unvalidated.
